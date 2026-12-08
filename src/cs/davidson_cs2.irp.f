! Complex Davidson of the CS-CIPSI, version 2 (option cs_dav_2).
!
! Same interface and same outputs as davidson_diag_hjj_sjj_complex_cs
! (diagonalization_hs2_complex_cs.irp.f): N_st_diag Ritz vectors normalized
! with the Hermitian product in u_in, their electronic energies and S2. The
! algorithm is the same (block Davidson with the diagonal preconditioner,
! Rayleigh-Ritz in an orthonormal basis, same S2 filter and same reference of
! the state following), but the subspace is handled incrementally:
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
!   - the subspace problem is solved by a block inverse iteration in most
!     iterations, by zggev without left eigenvectors otherwise;
!   - the extra vectors of the block are reused from one diagonalization to the
!     next one, and a Davidson that does not converge is called again with a
!     larger basis instead of a larger block.
!
! Subspace problem: the full zggev (m x m, all the Ritz vectors) is replaced,
! in most iterations, by a block inverse iteration on the nc = 2 N_st_diag Ritz vectors closest to the followed states
! (dv2cs_sub_inverse): one LU factorization of h - sigma per group of states,
! then a Rayleigh-Ritz of size nc. The full zggev is still done
!   - while the subspace is small (m <= 4 nc), where it is cheap;
!   - before accepting the convergence, and before each restart;
!   - when the result is doubtful: inverse iteration not converged, filters
!     relaxed, or overlap with the reference dropping by more than 10% in one
!     iteration;
!   - every dv2_sub_every iterations without state following, to detect a new
!     lower root.
! With state following, the extra vectors of the block are then the Ritz
! vectors closest to the states in the complex plane, instead of the lowest
! ones.
!
! Guess: the extra vectors of the block (N_st+1 to N_st_diag) are those of the
! previous call of diagonalize_ci_cs, mapped onto the current determinants
! (dv2cs_recycle). Only the columns of u_in left at 0 are filled with random
! vectors.
!
! Retries: diagonalize_ci_cs answers to a Davidson that does not converge by a
! larger basis (davidson_sze_max doubled, same N_st_diag, guess: all the vectors
! of the previous call) instead of a larger block. While the basis can still grow, a call is limited to dv2_grow_cycles cycles; once the
! memory or the number of determinants limits it, to dv2_max_cycles.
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
  ! Inverse iteration: largest residual (Ha) accepted for the eigenvectors of
  ! the subspace problem, and period of the full zggev without state following
  double precision, parameter   :: dv2_sub_tol = 1.d-7
  integer, parameter            :: dv2_sub_every = 10
  ! Number of cycles of a call while the basis can still grow
  integer, parameter            :: dv2_grow_cycles = 2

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

  ! Inverse iteration in the subspace
  logical                       :: partial, force_full, sub_ok, stop_now
  integer                       :: nr, nc, n_yc, m_yc, n_full, n_part
  complex*16, allocatable       :: Yc(:,:), ev_c(:), ev_st(:)
  double precision, allocatable :: ov_prev(:)
  ! Size of the basis
  integer                       :: n_cycles_max, n_blocks
  logical                       :: can_grow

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
  nc = 2*b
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
    ! LU factors of dv2cs_sub_inverse (one per group of states, at most N_st)
    r1 = r1 + 16.d0 * ( dble(N_st)*dble(ncol)**2 + 3.d0*dble(nc)*ncol ) / 1024.d0**3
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
  n_cycles_max = dv2_max_cycles
  n_blocks = itermax-1
  can_grow = (n_blocks >= davidson_sze_max) .and. (sze/b > davidson_sze_max)
  call dv2cs_basis_info('set', n_blocks, can_grow)
  if (can_grow) n_cycles_max = dv2_grow_cycles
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
  allocate(ev_st(N_st), ov_prev(N_st), Yc(ncol,nc), ev_c(nc))

  converged  = .False.
  force_full = .False.
  n_yc       = 0
  m_yc       = 0
  n_full     = 0
  n_part     = 0
  ev_st      = (0.d0,0.d0)
  ov_prev    = 0.d0
  n_best_rst = 0
  n_grace    = 0
  n_high     = 0
  ov_best    = 1.d0
  res        = huge(1.d0)
  res_best   = huge(1.d0)

  ! Guess: same random completion as the former Davidson. The non-zero vectors
  ! are kept (previous diagonalization or previous call)
  ! ----------------------------------------------------
  do k=N_st+1,b
    if (maxval(cdabs(u_in(1:sze,k))) > 0.d0) cycle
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
    if (itertot - n_best_rst > n_cycles_max) exit
    iter = 0
    diverged = .False.
    div_st   = .False.

    do
      iter = iter + 1

      ! Block inverse iteration instead of the full zggev
      partial = (.not. force_full) .and. (m > 4*nc) .and. (n_yc == nc)
      if (partial .and. (.not. state_following)) partial = (mod(iter,dv2_sub_every) /= 0)
      force_full = .False.

      ! Subspace problem and selection of the Ritz vectors (ysel, b columns)
      ! --------------------------------------------------------------------
      if (partial) then
        call dv2cs_sub_inverse(m, h, size(h,1), nc, Yc, size(Yc,1), m_yc, ev_c, N_st, ev_st, &
            state_following, dv2_sub_tol, ev, Y, size(Y,1), fin, sub_ok)
        if (.not. sub_ok) partial = .False.
      endif
      ! nr: number of Ritz vectors available
      if (partial) then
        nr = nc
        n_part += 1
      else
        nr = m
        n_full += 1
        A(1:m,1:m) = h(1:m,1:m)
        B_(1:m,1:m) = (0.d0,0.d0)
        do k = 1, m
          B_(k,k) = (1.d0,0.d0)
        enddo
        call dv2cs_zggev(A, B_, size(A,1), m, ev, Y, size(Y,1), fin, info)
      endif
      call dv2cs_ritz_values(m, nr, h, sp, size(h,1), Y, size(Y,1), lam, s2v, T, size(T,1))
      call dv2cs_filters(nr, s2v, state_ok, s2_loose)

      if (state_following) then
        call zgemm('C','N', nr, N_st, m, (1.d0,0.d0), Y, size(Y,1), c_ref, size(c_ref,1), &
            (0.d0,0.d0), T, size(T,1))
        do l = 1, N_st
          do k = 1, nr
            ov(k,l) = cdabs(T(k,l))
          enddo
        enddo
      endif

      ! Candidates by increasing real part of the energy
      do k = 1, nr
        iorder(k) = k
        ere(k) = dble(lam(k))
        if (.not. fin(k)) ere(k) = huge(1.d0)
      enddo
      call dsort(ere, iorder, nr)

      ! Global assignment: the pair (Ritz vector, state) of largest overlap
      ! first (lowest energy first without state following), a vector is
      ! never given to two states. The S2 filter is relaxed pass by pass for
      ! the states left without a candidate: cs_sf_s2_tol, then 0.6, then none.
      chosen = 0
      pass_of = 0
      used(1:nr) = .False.
      do p = 1, 3
        do
          best = -huge(1.d0)
          kbest = 0
          lbest = 0
          do l = 1, N_st
            if (chosen(l) /= 0) cycle
            do kk = 1, nr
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

      ! Doubtful result of the inverse iteration: same subspace, full zggev
      if (partial) then
        sub_ok = (minval(chosen) > 0) .and. (maxval(pass_of) == 1)
        do l = 1, N_st
          if (.not. sub_ok) exit
          if (state_following) sub_ok = (ov(chosen(l),l) > 0.9d0*ov_prev(l))
          if (sub_ok) then
            k = chosen(l)
            call zgemv('N', m, m, (1.d0,0.d0), h, size(h,1), Y(1,k), 1, (0.d0,0.d0), T, 1)
            T(1:m,1) = T(1:m,1) - ev(k)*Y(1:m,k)
            sub_ok = dsqrt(sum(dble(T(1:m,1))**2 + dimag(T(1:m,1))**2)) < dv2_sub_tol
          endif
        enddo
        if (.not. sub_ok) then
          force_full = .True.
          iter = iter - 1
          cycle
        endif
      endif

      ! With state following: candidates by increasing distance to the states
      if (state_following .and. (minval(chosen) > 0)) then
        do k = 1, nr
          iorder(k) = k
          ere(k) = huge(1.d0)
          if (.not. fin(k)) cycle
          do l = 1, N_st
            ere(k) = min(ere(k), cdabs(ev(k) - ev(chosen(l))))
          enddo
        enddo
        call dsort(ere, iorder, nr)
      endif

      ! Starting block and targets of the next inverse iteration
      n_yc = 0
      m_yc = m
      if (minval(chosen) > 0) then
        do l = 1, N_st
          n_yc += 1
          Yc(1:m,n_yc) = Y(1:m,chosen(l))
          ev_c(n_yc) = ev(chosen(l))
          ev_st(l)   = ev(chosen(l))
          if (state_following) ov_prev(l) = ov(chosen(l),l)
        enddo
        do kk = 1, nr
          if (n_yc == nc) exit
          k = iorder(kk)
          if ((.not. fin(k)) .or. any(chosen(1:N_st) == k)) cycle
          n_yc += 1
          Yc(1:m,n_yc) = Y(1:m,k)
          ev_c(n_yc) = ev(k)
        enddo
      endif

      do l = 1, N_st
        if (pass_of(l) == 2) then
          print *, 'cs_dav_2: no candidate with |S2-expected_s2| <', cs_sf_s2_tol, &
              'for state', l, '; S2 filter widened to 0.6'
        else if (pass_of(l) == 3) then
          print *, 'cs_dav_2: no candidate with the expected S2 for state', l, '; S2 filter dropped'
        endif
      enddo

      ! Order: the states, then the other vectors that pass the filter by
      ! increasing energy (distance to the states with state following), then
      ! the remaining ones
      nsel = 0
      do l = 1, N_st
        nsel += 1
        sel(nsel) = max(1,chosen(l))
      enddo
      do kk = 1, nr
        if (nsel == b) exit
        k = iorder(kk)
        if (used(k) .or. (.not. state_ok(k)) .or. (.not. fin(k))) cycle
        nsel += 1
        sel(nsel) = k
        used(k) = .True.
      enddo
      do kk = 1, nr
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
      stop_now = .False.
      if (.not. converged) then
        stop_now = qp_stop()
        if (stop_now) converged = .True.
      endif

      ! Full zggev in the same subspace before accepting the convergence and
      ! before a restart
      if (partial .and. (.not. stop_now) .and. (converged .or. (m + b > mmax))) then
        converged  = .False.
        force_full = .True.
        iter = iter - 1
        cycle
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
  write(6,'(A,I5,A,I5)') ' cs_dav_2: subspace problems: full zggev', n_full, &
      '  inverse iteration', n_part
  write(6,'(A)') ''
  call write_time(6)

  deallocate(U, W, S, S_d, h, sp, A, B_, Y, T, Q, q_s, c_ref, ev, lam, s2v)
  deallocate(ysel, lsel, s2sel, u_ref, xr, u_best, l_best, s2_best)
  deallocate(res, res_best, ov, ere, fin, state_ok, s2_loose, used)
  deallocate(ov_best, div_st, n_high)
  deallocate(iorder, sel, chosen, pass_of)
  deallocate(Yc, ev_c, ev_st, ov_prev)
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


subroutine dv2cs_sub_inverse(m, h, ldh, nc, Yc, ldyc, m_yc, ev_c, N_st, ev_st, follow, tol, ev, Y, ldy, fin, ok)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: nc eigenpairs of the subspace matrix h(m,m)
  ! close to the states, by block inverse iteration with a Rayleigh-Ritz
  ! projection.
  !
  ! Yc, ev_c : nc vectors (m_yc <= m rows, the others are zero) and eigenvalues
  ! of the previous iteration, starting block
  !
  ! ev_st : eigenvalues of the states at the previous iteration. The states
  ! closer than d_group share the same shift sigma (mean of the group); each
  ! vector of the block is iterated with the closest shift.
  !
  ! The shift is moved slightly off the eigenvalues, to keep the block well
  ! conditioned: by +1.d-3 i with state following, by -1.d-2 (just below
  ! the group in energy) otherwise.
  !
  ! ok is false if, after max_pass passes, the vector closest to a state has a
  ! residual |h y - ev y| >= tol, or if a factorization failed.
  END_DOC
  integer, intent(in)           :: m, ldh, nc, ldyc, m_yc, N_st, ldy
  complex*16, intent(in)        :: h(ldh,*), Yc(ldyc,nc), ev_c(nc), ev_st(N_st)
  logical, intent(in)           :: follow
  double precision, intent(in)  :: tol
  complex*16, intent(out)       :: ev(*)
  complex*16, intent(inout)     :: Y(ldy,*)
  logical, intent(out)          :: fin(*), ok

  double precision, parameter   :: d_group = 1.d-2
  integer, parameter            :: max_pass = 8
  integer                       :: ng, g, i, k, l, n, info, ipass, kbest
  integer, allocatable          :: ipiv(:,:), idx(:), n_in(:), grp(:)
  complex*16, allocatable       :: F(:,:,:), Z(:,:), R(:,:), hs(:,:), bs(:,:), ys(:,:), sigma(:), e_cur(:)
  double precision              :: rmax, nrm

  ok = .False.
  allocate(sigma(N_st), n_in(N_st))

  ! Groups of states
  ng = 0
  do l = 1, N_st
    g = 0
    do k = 1, ng
      if (cdabs(ev_st(l) - sigma(k)) < d_group) then
        g = k
        exit
      endif
    enddo
    if (g == 0) then
      ng = ng + 1
      g = ng
      sigma(g) = ev_st(l)
      n_in(g) = 1
    else
      sigma(g) = (sigma(g)*n_in(g) + ev_st(l)) / dble(n_in(g)+1)
      n_in(g) = n_in(g) + 1
    endif
  enddo
  do g = 1, ng
    if (follow) then
      sigma(g) = sigma(g) + (0.d0, 1.d-3)
    else
      sigma(g) = sigma(g) - (1.d-2, 0.d0)
    endif
  enddo

  allocate(F(m,m,ng), ipiv(m,ng), Z(m,nc), R(m,nc), idx(nc), grp(nc), e_cur(nc))
  allocate(hs(nc,nc), bs(nc,nc), ys(nc,nc))

  ! LU factorization of h - sigma
  do g = 1, ng
    F(1:m,1:m,g) = h(1:m,1:m)
    do i = 1, m
      F(i,i,g) = F(i,i,g) - sigma(g)
    enddo
    call zgetrf(m, m, F(1,1,g), m, ipiv(1,g), info)
    if (info /= 0) then
      deallocate(sigma, n_in, F, ipiv, Z, R, idx, grp, e_cur, hs, bs, ys)
      return
    endif
  enddo

  Y(1:m,1:nc) = (0.d0,0.d0)
  Y(1:m_yc,1:nc) = Yc(1:m_yc,1:nc)
  e_cur(1:nc) = ev_c(1:nc)

  do ipass = 1, max_pass

    ! Inverse iteration, each vector with the closest shift
    do k = 1, nc
      grp(k) = 1
      do g = 2, ng
        if (cdabs(e_cur(k) - sigma(g)) < cdabs(e_cur(k) - sigma(grp(k)))) grp(k) = g
      enddo
    enddo
    do g = 1, ng
      n = 0
      do k = 1, nc
        if (grp(k) /= g) cycle
        n = n + 1
        idx(n) = k
        R(1:m,n) = Y(1:m,k)
      enddo
      if (n == 0) cycle
      call zgetrs('N', m, n, F(1,1,g), m, ipiv(1,g), R, m, info)
      do i = 1, n
        nrm = dsqrt(sum(dble(R(1:m,i))**2 + dimag(R(1:m,i))**2))
        Z(1:m,idx(i)) = R(1:m,i) / nrm
      enddo
    enddo
    call ortho_qr_complex(Z, m, m, nc)

    ! Rayleigh-Ritz in the block
    call zgemm('N','N', m, nc, m, (1.d0,0.d0), h, ldh, Z, m, (0.d0,0.d0), R, m)
    call zgemm('C','N', nc, nc, m, (1.d0,0.d0), Z, m, R, m, (0.d0,0.d0), hs, nc)
    bs = (0.d0,0.d0)
    do k = 1, nc
      bs(k,k) = (1.d0,0.d0)
    enddo
    call dv2cs_zggev(hs, bs, nc, nc, ev, ys, nc, fin, info)
    if (info /= 0) exit
    do k = 1, nc
      nrm = dsqrt(sum(dble(ys(1:nc,k))**2 + dimag(ys(1:nc,k))**2))
      if (nrm > 0.d0) ys(1:nc,k) = ys(1:nc,k) / nrm
    enddo
    call zgemm('N','N', m, nc, nc, (1.d0,0.d0), Z, m, ys, nc, (0.d0,0.d0), Y, ldy)
    e_cur(1:nc) = ev(1:nc)

    ! Residual of the vector closest to each state: h Y = R ys
    call zgemm('N','N', m, nc, nc, (1.d0,0.d0), R, m, ys, nc, (0.d0,0.d0), Z, m)
    rmax = 0.d0
    do l = 1, N_st
      kbest = 1
      do k = 2, nc
        if (cdabs(ev(k) - ev_st(l)) < cdabs(ev(kbest) - ev_st(l))) kbest = k
      enddo
      rmax = max(rmax, dsqrt(sum(cdabs(Z(1:m,kbest) - ev(kbest)*Y(1:m,kbest))**2)))
    enddo
    if ((ipass >= 2) .and. (rmax < tol)) then
      ok = .True.
      exit
    endif

  enddo

  deallocate(sigma, n_in, F, ipiv, Z, R, idx, grp, e_cur, hs, bs, ys)
end


subroutine dv2cs_ritz_values(m, nr, h, sp, ldh, Y, ldy, lam, s2v, T, ldt)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: normalizes the nr columns of Y (Hermitian norm; U is orthonormal,
  ! so the Ritz vectors U y are normalized) and computes their Hermitian
  ! Rayleigh quotients lam = y^H h y and s2v = y^H sp y
  END_DOC
  integer, intent(in)       :: m, nr, ldh, ldy, ldt
  complex*16, intent(in)    :: h(ldh,*), sp(ldh,*)
  complex*16, intent(inout) :: Y(ldy,*), T(ldt,*)
  complex*16, intent(out)   :: lam(nr), s2v(nr)
  integer                   :: k
  double precision          :: nrm

  do k = 1, nr
    nrm = dsqrt(sum(dble(Y(1:m,k))**2 + dimag(Y(1:m,k))**2))
    if (nrm > 0.d0) Y(1:m,k) = Y(1:m,k) / nrm
  enddo
  call zgemm('N','N', m, nr, m, (1.d0,0.d0), h, ldh, Y, ldy, (0.d0,0.d0), T, ldt)
  do k = 1, nr
    lam(k) = sum(dconjg(Y(1:m,k)) * T(1:m,k))
  enddo
  call zgemm('N','N', m, nr, m, (1.d0,0.d0), sp, ldh, Y, ldy, (0.d0,0.d0), T, ldt)
  do k = 1, nr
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


subroutine dv2cs_recycle(action, nvec, u)
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Extra vectors of the block of the complex Davidson kept from one call of
  ! diagonalize_ci_cs to the next one (cs_dav_2).
  !
  ! u : N_states vectors of the states, then nvec - N_states extra vectors, on
  !     the current psi_det
  !
  ! action = 'store' : keeps the extra vectors u(:,N_states+1:nvec) with their
  !                    determinants, in memory (single precision: they are only
  !                    used as a guess).
  ! action = 'load'  : maps the vectors kept by the last 'store' onto the current
  !                    psi_det, which may be larger (next CIPSI iteration),
  !                    smaller (truncation at the next theta) or the same (scan
  !                    of theta in a fixed space), and writes them in
  !                    u(:,N_states+1:nvec). The states are not modified.
  !                    A vector is dropped if less than w_min of its weight is
  !                    left in the current space, or if it is almost a linear
  !                    combination of the states and of the previous vectors.
  !                    The columns left are set to 0: the Davidson fills them
  !                    with random vectors. The vectors kept are freed.
  END_DOC
  character*(*), intent(in)      :: action
  integer, intent(in)            :: nvec
  complex*16, intent(inout)      :: u(N_det,nvec)

  integer, save                  :: n_old = 0, nv_old = 0
  integer(bit_kind), allocatable, save :: det_old(:,:,:)
  complex*8, allocatable, save   :: vec_old(:,:)

  ! Smallest weight left after the mapping, and smallest norm left after the
  ! orthogonalization of a normalized vector
  double precision, parameter    :: w_min = 1.d-1, o_min = 1.d-1

  integer, external              :: get_index_in_psi_det_sorted_bit
  integer(bit_kind), allocatable :: det_srt(:,:,:)
  double precision, allocatable  :: pos(:,:), pos_srt(:,:)
  complex*16, allocatable        :: q(:,:)
  integer, allocatable           :: new_of(:), iorder(:)
  double precision               :: norm
  complex*16                     :: zz
  logical                        :: same
  integer                        :: i, j, k, kk, ipass, n_load, n_weight, n_dep

  if (action == 'store') then
    if (allocated(det_old)) deallocate(det_old)
    if (allocated(vec_old)) deallocate(vec_old)
    n_old  = 0
    nv_old = 0
    if (nvec <= N_states) return
    n_old  = N_det
    nv_old = nvec - N_states
    allocate(det_old(N_int,2,n_old), vec_old(n_old,nv_old))
    det_old(1:N_int,1:2,1:n_old) = psi_det(1:N_int,1:2,1:n_old)
    do k = 1, nv_old
      do i = 1, n_old
        vec_old(i,k) = cmplx(real(dble(u(i,N_states+k))), real(dimag(u(i,N_states+k))))
      enddo
    enddo
    return
  endif

  ! Load
  ! ----
  do k = N_states+1, nvec
    u(1:N_det,k) = (0.d0,0.d0)
  enddo
  if ((nv_old == 0) .or. (nvec <= N_states)) return

  ! Position in psi_det of each determinant kept (0 if absent)
  allocate(new_of(n_old))
  same = (n_old == N_det)
  if (same) then
    do i = 1, N_det
      do j = 1, 2
        do k = 1, N_int
          if (det_old(k,j,i) /= psi_det(k,j,i)) same = .False.
        enddo
      enddo
      if (.not. same) exit
    enddo
  endif
  if (same) then
    do i = 1, n_old
      new_of(i) = i
    enddo
  else
    ! Same mapping as remap_complex_guess
    allocate(det_srt(N_int,2,N_det), pos(N_det,1), pos_srt(N_det,1), iorder(N_det))
    do i = 1, N_det
      pos(i,1) = dble(i)
    enddo
    call sort_dets_by_det_search_key(N_det, psi_det, pos, N_det, det_srt, pos_srt, iorder, 1)
    PROVIDE psi_det_sorted_bit
    do i = 1, n_old
      new_of(i) = 0
      k = get_index_in_psi_det_sorted_bit(det_old(1,1,i), N_int)
      if (k > 0) new_of(i) = nint(pos_srt(k,1))
    enddo
    deallocate(det_srt, pos, pos_srt, iorder)
  endif

  ! Orthonormal basis of the states
  allocate(q(N_det,N_states))
  q(1:N_det,1:N_states) = u(1:N_det,1:N_states)
  call ortho_qr_complex(q, size(q,1), N_det, N_states)

  n_load   = 0
  n_weight = 0
  n_dep    = 0
  do kk = 1, nv_old
    if (N_states + n_load == nvec) exit
    k = N_states + n_load + 1

    u(1:N_det,k) = (0.d0,0.d0)
    do i = 1, n_old
      if (new_of(i) > 0) u(new_of(i),k) = dcmplx(dble(real(vec_old(i,kk))), dble(aimag(vec_old(i,kk))))
    enddo
    norm = sum(dble(u(1:N_det,k))**2 + dimag(u(1:N_det,k))**2)

    ! The vectors kept have a Hermitian norm of 1: norm is the weight left
    if (norm < w_min) then
      n_weight += 1
      u(1:N_det,k) = (0.d0,0.d0)
      cycle
    endif
    u(1:N_det,k) = u(1:N_det,k) / dsqrt(norm)

    ! Orthogonalization to the states and to the previous vectors
    do ipass = 1, 2
      do j = 1, N_states
        zz = sum(dconjg(q(1:N_det,j)) * u(1:N_det,k))
        u(1:N_det,k) = u(1:N_det,k) - zz * q(1:N_det,j)
      enddo
      do j = N_states+1, k-1
        zz = sum(dconjg(u(1:N_det,j)) * u(1:N_det,k))
        u(1:N_det,k) = u(1:N_det,k) - zz * u(1:N_det,j)
      enddo
    enddo
    norm = dsqrt(sum(dble(u(1:N_det,k))**2 + dimag(u(1:N_det,k))**2))
    if (norm < o_min) then
      n_dep += 1
      u(1:N_det,k) = (0.d0,0.d0)
      cycle
    endif
    u(1:N_det,k) = u(1:N_det,k) / norm
    n_load += 1
  enddo

  write(6,'(A,I5,A,I5,A,I5,A,I5,A,I10,A,I10)') ' cs_dav_2: ', n_load, ' vectors reused of', nv_old, &
      '  (dropped: weight', n_weight, ', dependent', n_dep, ')  N_det', n_old, ' ->', N_det

  deallocate(new_of, q, det_old, vec_old)
  n_old  = 0
  nv_old = 0
end


subroutine dv2cs_basis_info(action, n_blocks, can_grow)
  implicit none
  BEGIN_DOC
  ! Size of the basis of the last call of the complex Davidson (cs_dav_2), for
  ! the retries of diagonalize_ci_cs.
  !
  ! action = 'set' : called by davidson_cs2_hjj
  ! action = 'get' : called by diagonalize_ci_cs
  !
  ! n_blocks : number of blocks of N_states_diag vectors of the basis
  !
  ! can_grow : .false. if the basis was limited by the memory or by the number
  !            of determinants, and not by davidson_sze_max
  END_DOC
  character*(*), intent(in) :: action
  integer, intent(inout)    :: n_blocks
  logical, intent(inout)    :: can_grow

  integer, save             :: n_blocks_last = 0
  logical, save             :: can_grow_last = .False.

  if (action == 'set') then
    n_blocks_last = n_blocks
    can_grow_last = can_grow
  else
    n_blocks = n_blocks_last
    can_grow = can_grow_last
  endif
end
