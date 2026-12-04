! Complex Davidson of the CS-CIPSI, version 2 (option cs_dav_2).
!
! Same interface and same outputs as davidson_diag_hjj_sjj_complex_cs
! (diagonalization_hs2_complex_cs.irp.f): N_st_diag Ritz vectors normalized
! with the Hermitian product in u_in, their electronic energies and S2. The
! algorithm is the same (block Davidson with the diagonal preconditioner,
! Rayleigh-Ritz in an orthonormal basis, at most 7 cycles, same S2 filter and
! same reference of the state following), but the subspace is handled
! incrementally:
!
!   - only the new block is orthogonalized against the basis U (block
!     classical Gram-Schmidt in two passes, QR of the block, one more pass),
!     instead of a QR of the whole basis at each iteration;
!   - the projected matrices U^H H U and U^H S2 U are extended by the new rows
!     and columns only, and recomputed in full at each restart to limit the
!     drift of the round-off;
!   - the restart is a change of basis in the subspace (U Q, W Q, S Q with Q
!     orthonormal): no H|u> product at the restart;
!   - the overlaps of the state following are computed in the subspace from
!     c = U^H u_ref, the references being normalized (Hermitian overlaps <= 1),
!     and the Ritz vectors are assigned to the states globally (the pair of
!     largest overlap first, a vector is never given to two states);
!   - the Ritz vector of smallest residual of each state is kept: if, for
!     dv2_div_iters consecutive iterations, the residual is more than
!     dv2_div_factor times this best one and the Ritz vector has left it
!     (overlap below dv2_div_overlap or energy moved by more than dv2_div_de),
!     the Davidson restarts from it (at most dv2_max_best_restarts times, no
!     test in the dv2_grace iterations after such a restart, the cut cycle is
!     not counted), and it is returned when the Davidson does not converge;
!   - the subspace problem is solved by zggev without left eigenvectors.
!
! disk_based_davidson is not supported (the basis is kept in memory).
! The CAP counterpart is src/cap/davidson_cap2.irp.f (cap_dav_2).


subroutine davidson_cs2_hjj(dets_in,u_in,H_jj,s2_out,energies,dim_in,sze,N_st,N_st_diag_in,Nint,converged,u_ref_in)
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Complex Davidson for CS, version 2 (cs_dav_2). See the header of davidson_cs2.irp.f.
  !
  ! H_jj : diagonal of H_CS (electronic)
  !
  ! u_in : guess vectors, overwritten with the Ritz vectors (Hermitian norm)
  !
  ! u_ref_in : reference vectors of the state following when cs_sf_fix_ref is
  ! true (input vectors of diagonalize_ci_cs). Otherwise the reference is u_in
  ! in the first cycle, then the Ritz vectors of the last restart.
  END_DOC
  integer, intent(in)           :: dim_in, sze, N_st, N_st_diag_in, Nint
  integer(bit_kind), intent(in) :: dets_in(Nint,2,sze)
  complex*16, intent(in)        :: H_jj(sze)
  complex*16, intent(inout)     :: s2_out(N_st_diag_in)
  complex*16, intent(inout)     :: u_in(dim_in,N_st_diag_in)
  complex*16, intent(out)       :: energies(N_st_diag_in)
  logical, intent(inout)        :: converged
  complex*16, intent(in)        :: u_ref_in(dim_in,N_st)

  integer, parameter            :: dv2_max_cycles = 7
  double precision, parameter   :: dv2_div_factor = 1.d2
  integer, parameter            :: dv2_max_best_restarts = 2
  ! The residual of the complex Davidson oscillates by a factor 10 to 100 within
  ! a cycle: a divergence must last and move the vector away from the best one
  integer, parameter            :: dv2_div_iters = 3
  double precision, parameter   :: dv2_div_overlap = 0.9d0
  double precision, parameter   :: dv2_div_de = 1.d-3
  integer, parameter            :: dv2_grace = 5

  integer                       :: b, itermax, mmax, ncol, m, m1, nsel
  integer                       :: iter, itertot, i, j, k, kk, l, p, info, n_best_rst, n_grace
  integer                       :: nproc_target, maxab, kbest, lbest
  double precision              :: r1, r2, rss, sc, best, thr
  complex*16                    :: e_nuc, zz, d
  logical                       :: diverged
  character*(16384)             :: write_buffer
  double precision              :: to_print(5,N_st)

  complex*16, allocatable       :: U(:,:), W(:,:), S_d(:,:)
  complex*8,  allocatable       :: S(:,:), q_s(:,:)
  complex*16, allocatable       :: h(:,:), sp(:,:), c_ref(:,:), u_ref(:,:)
  complex*16, allocatable       :: A(:,:), B_(:,:), Y(:,:), T(:,:), Q(:,:), ev(:), lam(:), s2v(:)
  complex*16, allocatable       :: ysel(:,:), lsel(:), s2sel(:)
  complex*16, allocatable       :: xr(:,:), u_best(:,:), l_best(:), s2_best(:)
  double precision, allocatable :: res(:), res_best(:), ov(:,:), ere(:), ov_best(:)
  logical, allocatable          :: fin(:), state_ok(:), s2_loose(:), used(:), div_st(:)
  integer, allocatable          :: iorder(:), sel(:), chosen(:), pass_of(:), n_high(:)

  logical, external             :: qp_stop, dv2cs_accept

  include 'constants.include.F'

  b = N_st_diag_in
  if (b*3 > sze) then
    print *,  'error in Davidson :'
    print *,  'Increase n_det_max_full to ', b*3
    stop -1
  endif

  PROVIDE nuclear_repulsion expected_s2 psi_bilinear_matrix_order psi_bilinear_matrix_order_reverse threshold_davidson_pt2 threshold_davidson_from_pt2 theta_cs

  ! Same maximum size of the subspace as the former Davidson: itermax-1 blocks
  itermax = max(2,min(davidson_sze_max, sze/b))+1
  ! Total energy = electronic energy + e^{-i*theta} * nuclear repulsion
  e_nuc = dcmplx(dcos(theta_cs), -dsin(theta_cs)) * dcmplx(nuclear_repulsion, 0d0)

  call write_time(6)
  write(6,'(A)') ''
  write(6,'(A)') 'Davidson Diagonalization (cs_dav_2)'
  write(6,'(A)') '-----------------------------------'
  write(6,'(A)') ''

  ! Memory: U, W (complex*16) and S (complex*8) with ncol = (itermax-1)*b + 2*b
  ! columns (two blocks of work space for the Ritz vectors and the restart)
  nproc_target = nproc
  maxab = max(N_det_alpha_unique, N_det_beta_unique)+1
  call resident_memory(rss)
  do
    ncol = (itermax-1)*b + 2*b
    r1 = 8.d0 * ( 2.d0*2.d0*dble(sze)*ncol            &! U, W
                + 1.d0*dble(sze)*ncol                 &! S
                + 2.d0*dble(sze)*(b + 3*N_st)         &! S_d, xr, u_best, u_ref
                + 2.d0*7.d0*dble(ncol)**2             &! h, sp, A, B_, Y, T + zggev
                + 2.d0*6.d0*dble(b)*N_det             &! u_t, v_t, s_t in H_S2_u_0
                + 0.5d0*maxab                         &
                + nproc_target*(1.d0*N_int*maxab + 3.5d0*maxab) ) / 1024.d0**3
    if (nproc_target == 0) then
      call check_mem(r1,irp_here)
      nproc_target = 1
      exit
    endif
    if (r1+rss < qp_max_mem) exit
    if (itermax > 3) then
      itermax = itermax - 1
    else
      nproc_target = nproc_target - 1
    endif
  enddo
  nthreads_davidson = nproc_target
  TOUCH nthreads_davidson
  mmax = (itermax-1)*b
  ncol = mmax + 2*b

  call write_int(6,N_st,'Number of states')
  call write_int(6,b,'Number of states in diagonalization')
  call write_int(6,sze,'Number of determinants')
  call write_int(6,nproc_target,'Number of threads for diagonalization')
  call write_int(6,mmax,'Maximum size of the subspace')
  call write_double(6, r1, 'Memory(Gb)')
  if (disk_based_davidson) print *, 'cs_dav_2: disk_based_davidson is not supported, ignored'

  write(6,'(A)') ''
  write_buffer = '======'
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ ================ ========== ========== =========='
  enddo
  write(6,'(A)') write_buffer(1:6+41*N_st*2)
  write_buffer = ' Iter'
  do i=1,N_st
    write_buffer = trim(write_buffer)//'       Energy                           S^2                Residual             '
  enddo
  write(6,'(A)') write_buffer(1:6+41*N_st*2)
  write_buffer = '======'
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ ================ ========== ========== =========='
  enddo
  write(6,'(A)') write_buffer(1:6+41*N_st*2)

  allocate(U(sze,ncol), W(sze,ncol), S(sze,ncol), S_d(sze,b))
  allocate(h(ncol,ncol), sp(ncol,ncol), A(ncol,ncol), B_(ncol,ncol), Y(ncol,ncol), T(ncol,ncol))
  allocate(Q(ncol,b), q_s(ncol,b), c_ref(ncol,N_st), ev(ncol), lam(ncol), s2v(ncol))
  allocate(ysel(ncol,b), lsel(b), s2sel(b))
  allocate(u_ref(sze,N_st), xr(sze,N_st), u_best(sze,N_st), l_best(N_st), s2_best(N_st))
  allocate(res(b), res_best(N_st), ov(ncol,N_st), ere(ncol))
  allocate(ov_best(N_st), div_st(N_st), n_high(N_st))
  allocate(fin(ncol), state_ok(ncol), s2_loose(ncol), used(ncol))
  allocate(iorder(ncol), sel(b), chosen(N_st), pass_of(N_st))

  converged  = .False.
  n_best_rst = 0
  n_grace    = 0
  n_high     = 0
  ov_best    = 1.d0
  res        = huge(1.d0)
  res_best   = huge(1.d0)

  ! Guess: same random completion as the former Davidson
  ! ----------------------------------------------------
  do k=N_st+1,b
    do i=1,sze
      call random_number(r1)
      call random_number(r2)
      r1 = dsqrt(-2.d0*dlog(r1))
      r2 = dtwo_pi*r2
      u_in(i,k) = dcmplx(r1*dcos(r2),0d0) * u_in(i,k-N_st)
    enddo
    u_in(k,k) = u_in(k,k) + (10.d0,0d0)
  enddo

  ! References of the state following, normalized: u_ref_in (cs_sf_fix_ref),
  ! or the input vectors in the first cycle (then the Ritz vectors of the last
  ! restart)
  do l = 1, N_st
    if (cs_sf_fix_ref) then
      u_ref(1:sze,l) = u_ref_in(1:sze,l)
    else
      u_ref(1:sze,l) = u_in(1:sze,l)
    endif
    call normalize_complex(u_ref(1,l),sze)
  enddo

  ! First basis: guess vectors, orthonormalized, with their H and S2 products
  do k = 1, b
    U(1:sze,k) = u_in(1:sze,k)
  enddo
  call ortho_qr_complex(U,size(U,1),sze,b)
  call H_S2_u_0_nstates_openmp_complex_cs(W,S_d,U,b,sze)
  do k = 1, b
    S(1:sze,k) = cmplx(real(dble(S_d(1:sze,k))), real(dimag(S_d(1:sze,k))))
  enddo
  m = b
  call dv2cs_full_proj(U, W, S, S_d, sze, m, b, h, sp, size(h,1), u_ref, N_st, c_ref)

  itertot = 0
  do while (.not. converged)
    itertot = itertot + 1
    ! The cycles cut by a restart from the best vectors are not counted
    if (itertot - n_best_rst > dv2_max_cycles) exit
    iter = 0
    diverged = .False.
    div_st   = .False.

    do
      iter = iter + 1

      ! Subspace problem and selection of the Ritz vectors (ysel, b columns)
      ! --------------------------------------------------------------------
      A(1:m,1:m) = h(1:m,1:m)
      B_(1:m,1:m) = (0.d0,0.d0)
      do k = 1, m
        B_(k,k) = (1.d0,0.d0)
      enddo
      call dv2cs_zggev(A, B_, size(A,1), m, ev, Y, size(Y,1), fin, info)
      call dv2cs_ritz_values(m, h, sp, size(h,1), Y, size(Y,1), lam, s2v, T, size(T,1))
      call dv2cs_filters(m, s2v, state_ok, s2_loose)

      if (state_following) then
        call zgemm('C','N', m, N_st, m, (1.d0,0.d0), Y, size(Y,1), c_ref, size(c_ref,1), &
            (0.d0,0.d0), T, size(T,1))
        do l = 1, N_st
          do k = 1, m
            ov(k,l) = cdabs(T(k,l))
          enddo
        enddo
      endif

      ! Candidates by increasing real part of the energy
      do k = 1, m
        iorder(k) = k
        ere(k) = dble(lam(k))
        if (.not. fin(k)) ere(k) = huge(1.d0)
      enddo
      call dsort(ere, iorder, m)

      ! Global assignment: the pair (Ritz vector, state) of largest overlap
      ! first (lowest energy first without state following), a vector is
      ! never given to two states. The S2 filter is relaxed pass by pass for
      ! the states left without a candidate: cs_sf_s2_tol, then 0.6, then none.
      chosen = 0
      pass_of = 0
      used(1:m) = .False.
      do p = 1, 3
        do
          best = -huge(1.d0)
          kbest = 0
          lbest = 0
          do l = 1, N_st
            if (chosen(l) /= 0) cycle
            do kk = 1, m
              k = iorder(kk)
              if (used(k) .or. (.not. fin(k))) cycle
              if (.not. dv2cs_accept(p, state_ok(k), s2_loose(k))) cycle
              if (state_following) then
                sc = ov(k,l)
              else
                sc = -dble(kk)
              endif
              if (sc > best) then
                best = sc
                kbest = k
                lbest = l
              endif
            enddo
          enddo
          if (kbest == 0) exit
          chosen(lbest) = kbest
          used(kbest) = .True.
          pass_of(lbest) = p
        enddo
        if (minval(chosen) > 0) exit
      enddo
      do l = 1, N_st
        if (pass_of(l) == 2) then
          print *, 'cs_dav_2: no candidate with |S2-expected_s2| <', cs_sf_s2_tol, &
              'for state', l, '; S2 filter widened to 0.6'
        else if (pass_of(l) == 3) then
          print *, 'cs_dav_2: no candidate with the expected S2 for state', l, '; S2 filter dropped'
        endif
      enddo

      ! Order: the states, then the other vectors that pass the filter by
      ! increasing energy, then the remaining ones
      nsel = 0
      do l = 1, N_st
        nsel += 1
        sel(nsel) = max(1,chosen(l))
      enddo
      do kk = 1, m
        if (nsel == b) exit
        k = iorder(kk)
        if (used(k) .or. (.not. state_ok(k)) .or. (.not. fin(k))) cycle
        nsel += 1
        sel(nsel) = k
        used(k) = .True.
      enddo
      do kk = 1, m
        if (nsel == b) exit
        k = iorder(kk)
        if (used(k)) cycle
        nsel += 1
        sel(nsel) = k
        used(k) = .True.
      enddo
      do j = 1, b
        ysel(1:m,j) = Y(1:m,sel(j))
        lsel(j)  = lam(sel(j))
        s2sel(j) = s2v(sel(j))
      enddo

      ! Ritz vectors X = U ysel (work columns m+1:m+b of U), W ysel, and the
      ! preconditioned residuals (in S_d)
      ! -------------------------------------------------------------------
      call zgemm('N','N', sze, b, m, (1.d0,0.d0), U, size(U,1), ysel, size(ysel,1), &
          (0.d0,0.d0), U(1,m+1), size(U,1))
      call zgemm('N','N', sze, b, m, (1.d0,0.d0), W, size(W,1), ysel, size(ysel,1), &
          (0.d0,0.d0), W(1,m+1), size(W,1))
      do l = 1, N_st
        xr(1:sze,l) = U(1:sze,m+l)
      enddo

      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k,d)
      do k = 1, b
        do i = 1, sze
          d = H_jj(i) - lsel(k)
          if (dabs(dble(d)) < 1.d-2) d = dcmplx(dsign(1.d-2, dble(d)), dimag(d))
          S_d(i,k) = (lsel(k) * U(i,m+k) - W(i,m+k)) / d
        enddo
      enddo
      !$OMP END PARALLEL DO

      do k = 1, N_st
        ! Hermitian norm of the residual: real and positive
        res(k) = sum(dble(S_d(1:sze,k))**2 + dimag(S_d(1:sze,k))**2)
        to_print(1,k) = dble(lsel(k) + e_nuc)
        to_print(2,k) = dimag(lsel(k) + e_nuc)
        to_print(3,k) = dble(s2sel(k))
        to_print(4,k) = dimag(s2sel(k))
        to_print(5,k) = res(k)
        ! Best Ritz vector of the state
        if (res(k) < res_best(k)) then
          res_best(k) = res(k)
          u_best(1:sze,k) = xr(1:sze,k)
          l_best(k)  = lsel(k)
          s2_best(k) = s2sel(k)
        endif
      enddo

      if ((itertot > 1) .and. (iter == 1)) then
        continue
      else
        write(*,'(1X,I3,1X,100(1X,F16.10,1X,F16.10,1X,ES10.2,1X,ES10.2,1X,ES10.2))') iter-1, to_print(1:5,1:N_st)
      endif

      if (iter > 1) then
        if (threshold_davidson_from_pt2) then
          thr = threshold_davidson_pt2
        else
          thr = threshold_davidson
        endif
        converged = maxval(res(1:N_st)) < thr
      endif
      if (maxval(res(1:N_st)) > 1.d8) then
        print *, 'Davidson failed'
        stop -1
      endif
      if (.not. converged) then
        if (qp_stop()) converged = .True.
      endif

      if (converged) then
        do k = 1, b
          u_in(1:sze,k) = U(1:sze,m+k)
          energies(k) = lsel(k)
          s2_out(k)   = s2sel(k)
        enddo
        exit
      endif

      ! Divergence after a near convergence: restart from the best vectors.
      ! State l diverges when, for dv2_div_iters consecutive iterations, its
      ! residual is more than dv2_div_factor times its best one (< 1e-4) and
      ! its Ritz vector has left the best one (|<x|u_best>| < dv2_div_overlap
      ! or |E - E_best| > dv2_div_de). No test in the dv2_grace iterations
      ! after such a restart.
      if (n_grace > 0) then
        n_grace = n_grace - 1
      else if (n_best_rst < dv2_max_best_restarts) then
        do l = 1, N_st
          if ((res_best(l) < 1.d-4) .and. (res(l) > dv2_div_factor*res_best(l))) then
            n_high(l) = n_high(l) + 1
          else
            n_high(l) = 0
          endif
          if (n_high(l) >= dv2_div_iters) then
            zz = (0.d0,0.d0)
            !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i) REDUCTION(+:zz)
            do i = 1, sze
              zz = zz + dconjg(u_best(i,l)) * xr(i,l)
            enddo
            !$OMP END PARALLEL DO
            ov_best(l) = cdabs(zz)
            div_st(l) = (ov_best(l) < dv2_div_overlap) .or. (cdabs(lsel(l) - l_best(l)) > dv2_div_de)
            if (div_st(l)) diverged = .True.
          endif
        enddo
      endif
      if (diverged) exit

      ! Restart when the next block does not fit
      if (m + b > mmax) exit

      ! Expansion of the subspace by the new block
      ! ------------------------------------------
      do k = 1, b
        U(1:sze,m+k) = S_d(1:sze,k)
      enddo
      call dv2cs_orthonormalize_block(U, size(U,1), sze, m, b)

      call H_S2_u_0_nstates_openmp_complex_cs(W(1,m+1),S_d,U(1,m+1),b,sze)
      do k = 1, b
        S(1:sze,m+k) = cmplx(real(dble(S_d(1:sze,k))), real(dimag(S_d(1:sze,k))))
      enddo

      ! New columns and rows of U^H S2 U (S2 is Hermitian)
      m1 = m + b
      call zgemm('C','N', m1, b, sze, (1.d0,0.d0), U, size(U,1), S_d, size(S_d,1), &
          (0.d0,0.d0), sp(1,m+1), size(sp,1))
      do j = 1, m
        do i = m+1, m1
          sp(i,j) = dconjg(sp(j,i))
        enddo
      enddo

      ! New columns and rows of U^H H U and of U^H u_ref
      call zgemm('C','N', m1, b, sze, (1.d0,0.d0), U, size(U,1), W(1,m+1), size(W,1), &
          (0.d0,0.d0), h(1,m+1), size(h,1))
      call zgemm('C','N', b, m, sze, (1.d0,0.d0), U(1,m+1), size(U,1), W, size(W,1), &
          (0.d0,0.d0), h(m+1,1), size(h,1))
      call zgemm('C','N', b, N_st, sze, (1.d0,0.d0), U(1,m+1), size(U,1), u_ref, size(u_ref,1), &
          (0.d0,0.d0), c_ref(m+1,1), size(c_ref,1))
      m = m1

    enddo

    if (converged) exit

    ! Restart
    ! -------
    ! Ritz vectors of this cycle, returned if the Davidson stops here
    do k = 1, b
      u_in(1:sze,k) = U(1:sze,m+k)
      energies(k) = lsel(k)
      s2_out(k)   = s2sel(k)
    enddo
    ! Reference of the state following: the Ritz vectors of the last restart
    if (.not. cs_sf_fix_ref) then
      do l = 1, N_st
        u_ref(1:sze,l) = U(1:sze,m+l)
        call normalize_complex(u_ref(1,l),sze)
      enddo
    endif

    if (diverged) then
      ! New basis: Ritz vectors, the diverging states replaced by their best
      ! vector; H and S2 applied again (b products)
      n_best_rst += 1
      do k = 1, b
        U(1:sze,k) = U(1:sze,m+k)
      enddo
      do l = 1, N_st
        if (div_st(l)) then
          U(1:sze,l) = u_best(1:sze,l)
          write(6,'(A,I2,A,ES10.2,A,ES10.2)') ' cs_dav_2: restart from the best vector for state', l, &
              '  residual', res(l), '  best', res_best(l)
        endif
      enddo
      n_grace = dv2_grace
      n_high  = 0
      call ortho_qr_complex(U,size(U,1),sze,b)
      call H_S2_u_0_nstates_openmp_complex_cs(W,S_d,U,b,sze)
      do k = 1, b
        S(1:sze,k) = cmplx(real(dble(S_d(1:sze,k))), real(dimag(S_d(1:sze,k))))
      enddo
    else
      ! Change of basis in the subspace: Q = orthonormalized ysel, U Q, W Q, S Q
      Q(1:m,1:b) = ysel(1:m,1:b)
      call ortho_qr_complex(Q,size(Q,1),m,b)
      q_s(1:m,1:b) = cmplx(real(dble(Q(1:m,1:b))), real(dimag(Q(1:m,1:b))))
      call zgemm('N','N', sze, b, m, (1.d0,0.d0), U, size(U,1), Q, size(Q,1), &
          (0.d0,0.d0), U(1,m+1), size(U,1))
      call zgemm('N','N', sze, b, m, (1.d0,0.d0), W, size(W,1), Q, size(Q,1), &
          (0.d0,0.d0), W(1,m+1), size(W,1))
      call cgemm('N','N', sze, b, m, (1.,0.), S, size(S,1), q_s, size(q_s,1), &
          (0.,0.), S(1,m+1), size(S,1))
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k)
      do k = 1, b
        do i = 1, sze
          U(i,k) = U(i,m+k)
          W(i,k) = W(i,m+k)
          S(i,k) = S(i,m+k)
        enddo
      enddo
      !$OMP END PARALLEL DO
    endif
    m = b
    ! Projections recomputed in full (round-off of the incremental updates)
    call dv2cs_full_proj(U, W, S, S_d, sze, m, b, h, sp, size(h,1), u_ref, N_st, c_ref)

  enddo

  ! Not converged: the best Ritz vector of each state is returned if its
  ! residual is smaller than the one of the last vector
  if (.not. converged) then
    do l = 1, N_st
      if (res_best(l) < res(l)) then
        u_in(1:sze,l) = u_best(1:sze,l)
        energies(l) = l_best(l)
        s2_out(l)   = s2_best(l)
        write(6,'(A,I2,A,ES10.2,A,ES10.2)') ' cs_dav_2: not converged, best vector returned for state', l, &
            '  residual', res_best(l), '  last', res(l)
      endif
    enddo
  endif

  write_buffer = '======'
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ ================ ========== ========== =========='
  enddo
  write(6,'(A)') trim(write_buffer)
  write(6,'(A)') ''
  call write_time(6)

  deallocate(U, W, S, S_d, h, sp, A, B_, Y, T, Q, q_s, c_ref, ev, lam, s2v)
  deallocate(ysel, lsel, s2sel, u_ref, xr, u_best, l_best, s2_best)
  deallocate(res, res_best, ov, ere, fin, state_ok, s2_loose, used)
  deallocate(ov_best, div_st, n_high)
  deallocate(iorder, sel, chosen, pass_of)
  FREE nthreads_davidson
end


subroutine dv2cs_full_proj(U, W, S, S_d, sze, m, b, h, sp, ldh, u_ref, N_st, c_ref)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: projections on the m first vectors of U: h = U^H W, sp = U^H S2 U
  ! (S converted to double precision by blocks of b columns in S_d) and
  ! c_ref = U^H u_ref
  END_DOC
  integer, intent(in)       :: sze, m, b, ldh, N_st
  complex*16, intent(in)    :: U(sze,*), W(sze,*), u_ref(sze,N_st)
  complex*8,  intent(in)    :: S(sze,*)
  complex*16, intent(inout) :: S_d(sze,b), h(ldh,*), sp(ldh,*), c_ref(ldh,N_st)
  integer                   :: i, j, k, nb

  call zgemm('C','N', m, m, sze, (1.d0,0.d0), U, sze, W, sze, (0.d0,0.d0), h, ldh)
  do j = 1, m, b
    nb = min(b, m-j+1)
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k)
    do k = 1, nb
      do i = 1, sze
        S_d(i,k) = dcmplx(dble(S(i,j+k-1)), dble(aimag(S(i,j+k-1))))
      enddo
    enddo
    !$OMP END PARALLEL DO
    call zgemm('C','N', m, nb, sze, (1.d0,0.d0), U, sze, S_d, sze, (0.d0,0.d0), sp(1,j), ldh)
  enddo
  call zgemm('C','N', m, N_st, sze, (1.d0,0.d0), U, sze, u_ref, sze, (0.d0,0.d0), c_ref, ldh)
end


subroutine dv2cs_orthonormalize_block(U, ldu, sze, m, nb)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: orthonormalizes the columns m+1:m+nb of U against the columns
  ! 1:m (orthonormal) and among themselves: two passes of block classical
  ! Gram-Schmidt, QR of the block, one more pass and QR (a column that was
  ! almost in the span of U is replaced by a direction orthogonal to it)
  END_DOC
  integer, intent(in)       :: ldu, sze, m, nb
  complex*16, intent(inout) :: U(ldu,*)
  complex*16, allocatable   :: T(:,:)
  integer                   :: ipass

  allocate(T(max(1,m),nb))
  do ipass = 1, 3
    if (m > 0) then
      call zgemm('C','N', m, nb, sze, (1.d0,0.d0), U, ldu, U(1,m+1), ldu, (0.d0,0.d0), T, size(T,1))
      call zgemm('N','N', sze, nb, m, (-1.d0,0.d0), U, ldu, T, size(T,1), (1.d0,0.d0), U(1,m+1), ldu)
    endif
    if (ipass >= 2) call ortho_qr_complex(U(1,m+1), ldu, sze, nb)
  enddo
  deallocate(T)
end


subroutine dv2cs_zggev(A, B, lda, n, ev, Y, ldy, fin, info)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: generalized eigenproblem A y = ev B y with zggev, right
  ! eigenvectors only (A and B are overwritten). fin(k) is false for an
  ! infinite eigenvalue (|beta| negligible).
  END_DOC
  integer, intent(in)       :: lda, n, ldy
  complex*16, intent(inout) :: A(lda,n), B(lda,n)
  complex*16, intent(out)   :: ev(n), Y(ldy,n)
  logical, intent(out)      :: fin(n)
  integer, intent(out)      :: info
  complex*16, allocatable   :: alpha(:), beta(:), vl(:,:), work(:)
  double precision, allocatable :: rwork(:)
  integer                   :: lwork, k

  allocate(alpha(n), beta(n), vl(1,1), work(1), rwork(8*n))
  lwork = -1
  call zggev('N','V', n, A, lda, B, lda, alpha, beta, vl, 1, Y, ldy, work, lwork, rwork, info)
  lwork = int(work(1))
  deallocate(work)
  allocate(work(lwork))
  call zggev('N','V', n, A, lda, B, lda, alpha, beta, vl, 1, Y, ldy, work, lwork, rwork, info)
  if (info /= 0) then
    print *, 'cs_dav_2: zggev info =', info
  endif
  do k = 1, n
    fin(k) = (info == 0) .and. (cdabs(beta(k)) > 1.d-12 * max(1.d0, cdabs(alpha(k))))
    if (fin(k)) then
      ev(k) = alpha(k) / beta(k)
    else
      ev(k) = (0.d0,0.d0)
    endif
  enddo
  deallocate(alpha, beta, vl, work, rwork)
end


subroutine dv2cs_ritz_values(m, h, sp, ldh, Y, ldy, lam, s2v, T, ldt)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: normalizes the columns of Y (Hermitian norm; U is orthonormal,
  ! so the Ritz vectors U y are normalized) and computes their Hermitian
  ! Rayleigh quotients lam = y^H h y and s2v = y^H sp y
  END_DOC
  integer, intent(in)       :: m, ldh, ldy, ldt
  complex*16, intent(in)    :: h(ldh,*), sp(ldh,*)
  complex*16, intent(inout) :: Y(ldy,*), T(ldt,*)
  complex*16, intent(out)   :: lam(m), s2v(m)
  integer                   :: k
  double precision          :: nrm

  do k = 1, m
    nrm = dsqrt(sum(dble(Y(1:m,k))**2 + dimag(Y(1:m,k))**2))
    if (nrm > 0.d0) Y(1:m,k) = Y(1:m,k) / nrm
  enddo
  call zgemm('N','N', m, m, m, (1.d0,0.d0), h, ldh, Y, ldy, (0.d0,0.d0), T, ldt)
  do k = 1, m
    lam(k) = sum(dconjg(Y(1:m,k)) * T(1:m,k))
  enddo
  call zgemm('N','N', m, m, m, (1.d0,0.d0), sp, ldh, Y, ldy, (0.d0,0.d0), T, ldt)
  do k = 1, m
    s2v(k) = sum(dconjg(Y(1:m,k)) * T(1:m,k))
  enddo
end


subroutine dv2cs_filters(m, s2v, state_ok, s2_loose)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: S2 filter of the state following, as in the former Davidson:
  ! |S2 - expected_s2| < cs_sf_s2_tol with state following (state_ok), the
  ! 0.6 filter otherwise and as a first relaxation (s2_loose), with
  ! only_expected_s2
  END_DOC
  integer, intent(in)     :: m
  complex*16, intent(in)  :: s2v(m)
  logical, intent(out)    :: state_ok(m), s2_loose(m)
  integer                 :: k

  do k = 1, m
    if (only_expected_s2) then
      s2_loose(k) = (dabs(dble(s2v(k))-expected_s2) < 0.6d0) .and. (dabs(dimag(s2v(k))) < 0.1d0)
      if (state_following) then
        state_ok(k) = s2_loose(k) .and. (dabs(dble(s2v(k))-expected_s2) < cs_sf_s2_tol)
      else
        state_ok(k) = s2_loose(k)
      endif
    else
      s2_loose(k) = .True.
      state_ok(k) = .True.
    endif
  enddo
end


logical function dv2cs_accept(p, state_ok, s2_loose)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: S2 filter of pass p of the state following. 1: cs_sf_s2_tol;
  ! 2: widened to 0.6; 3: none
  END_DOC
  integer, intent(in) :: p
  logical, intent(in) :: state_ok, s2_loose

  select case (p)
    case (1)
      dv2cs_accept = state_ok
    case (2)
      dv2cs_accept = s2_loose
    case default
      dv2cs_accept = .True.
  end select
end
