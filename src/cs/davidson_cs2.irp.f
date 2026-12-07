! Complex Davidson of the CS-CIPSI, version 2 (option cs_dav_2).
!
! Same interface and same outputs as davidson_diag_hjj_sjj_complex_cs
! (diagonalization_hs2_complex_cs.irp.f): N_st_diag Ritz vectors normalized
! with the Hermitian product in u_in, their energies (electronic, as before)
! and S2. The algorithm is the same (block Davidson with the diagonal
! preconditioner, Rayleigh-Ritz in an orthonormal basis, same filters of the
! state following), but the subspace is handled incrementally:
!
!   - only the new block is orthogonalized against the basis U (block
!     classical Gram-Schmidt in two passes, QR of the block, one more pass),
!     instead of a QR of the whole basis at each iteration;
!   - the projected matrices U^H H U and U^H S2 U (and W^H W for the harmonic
!     Ritz vectors) are extended by the new rows and columns only, and
!     recomputed in full at each restart to limit the drift of the round-off;
!   - the restart is a change of basis in the subspace (U Q, W Q, S Q with Q
!     orthonormal): no H|u> product at the restart;
!   - the overlaps of the state following are computed in the subspace from
!     c = U^H u_ref, the references being normalized (overlaps <= 1);
!   - the Ritz vector of smallest residual of each state is kept: if, for
!     dv2_div_iters consecutive iterations, the residual is more than
!     dv2_div_factor times this best one and the Ritz vector has left it
!     (overlap below dv2_div_overlap or energy moved by more than dv2_div_de),
!     the Davidson restarts from it (at most dv2_max_best_restarts times, no
!     test in the dv2_grace iterations after such a restart, the cut cycle
!     is not counted), and it is returned when the Davidson does not converge;
!   - the subspace problem is solved by zggev without left eigenvectors.
!
! With cs_dav_sub_inv, the full zggev of the subspace problem (m x m, all the
! Ritz vectors) is replaced, at most iterations, by a block inverse iteration
! on the nc = 2 N_st_diag Ritz vectors closest to the followed states
! (dv2_sub_inverse): one LU factorization of h - sigma per group of states,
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
! ones. Not available with cs_harmonic_ritz (ignored).
!
! With cs_dav_recycle, the extra vectors of the block (N_st+1 to N_st_diag) are
! those of the previous call of diagonalize_ci_cs, mapped onto the current
! determinants (dav_recycle_cs.irp.f), and the retries of diagonalize_ci_cs keep
! the extra vectors of the unconverged call. Only the columns left at 0 are
! filled with random vectors.
!
! With cs_dav_grow, diagonalize_ci_cs answers to a Davidson that does not
! converge by a larger basis (davidson_sze_max doubled, same N_st_diag, guess:
! all the vectors of the previous call) instead of a larger block. While the
! basis can still grow, a call is limited to dv2_grow_cycles cycles; once the
! memory or the number of determinants limits it, to cs_dav_max_cycles.
!
! With cs_dav_sparse_h, the matrix elements of H, T and S2 are computed once and
! kept in memory for the diagonalization (sparse_h_cs.irp.f), if they fit in
! QP_MAXMEM together with the basis. The basis has the priority: the matrix is
! freed if a larger basis (cs_dav_grow) needs its memory.
!
! With cs_harmonic_ritz, the Ritz vectors of each state are the harmonic Ritz
! vectors around a target sigma_l, the Hermitian Rayleigh quotient of u_fix
! (input vectors of diagonalize_ci_cs): the candidates are the N_st_diag
! harmonic Ritz values closest to sigma_l, and the state following chooses
! among them (maximum overlap), or the closest one without state following.
! The energy of a harmonic Ritz vector is its Hermitian Rayleigh quotient.
!
! Not supported (the option is ignored with a warning): cs_debug_state_following,
! the c-normalized overlap (cs_sf_hermitian_overlap false), disk_based_davidson.


subroutine davidson_cs2_hjj(dets_in,u_in,H_jj,s2_out,energies,dim_in,sze,N_st,N_st_diag_in,Nint,converged,u_fix)
  use bitmasks
  use sparse_h_cs_module
  implicit none
  BEGIN_DOC
  ! Complex Davidson for CS, version 2 (cs_dav_2). See the header of davidson_cs2.irp.f.
  !
  ! H_jj : diagonal of H_CS (electronic)
  !
  ! u_in : guess vectors, overwritten with the Ritz vectors (Hermitian norm)
  !
  ! u_fix : reference vectors of the state following with cs_sf_theta_ref and
  ! targets of cs_harmonic_ritz and cs_sf_window
  END_DOC
  integer, intent(in)           :: dim_in, sze, N_st, N_st_diag_in, Nint
  integer(bit_kind), intent(in) :: dets_in(Nint,2,sze)
  complex*16, intent(in)        :: H_jj(sze)
  complex*16, intent(inout)     :: s2_out(N_st_diag_in)
  complex*16, intent(inout)     :: u_in(dim_in,N_st_diag_in)
  complex*16, intent(out)       :: energies(N_st_diag_in)
  logical, intent(inout)        :: converged
  complex*16, intent(in)        :: u_fix(dim_in,N_st)

  double precision, parameter   :: dv2_div_factor = 1.d2
  integer, parameter            :: dv2_max_best_restarts = 2
  ! The residual of the complex Davidson oscillates by a factor 10 to 100 within
  ! a cycle: a divergence must last and move the vector away from the best one
  integer, parameter            :: dv2_div_iters = 3
  double precision, parameter   :: dv2_div_overlap = 0.9d0
  double precision, parameter   :: dv2_div_de = 1.d-3
  integer, parameter            :: dv2_grace = 5
  ! cs_dav_sub_inv: largest residual (Ha) accepted for the eigenvectors of the
  ! subspace problem, and period of the full zggev without state following
  double precision, parameter   :: dv2_sub_tol = 1.d-7
  integer, parameter            :: dv2_sub_every = 10
  ! cs_dav_grow: number of cycles of a call while the basis can still grow
  integer, parameter            :: dv2_grow_cycles = 2

  integer                       :: b, itermax, mmax, ncol, m, m1, m_prev, nq, nsel, msub
  integer                       :: iter, itertot, i, j, k, kk, l, p, info, n_best_rst, n_grace
  integer                       :: nproc_target, maxab, kbest, lbest, idx0, nnear, nacc
  integer                       :: quota, nextra, n_rej_s2, n_rej_im, n_rej_win, n_thick
  double precision              :: r1, r2, rss, sc, best, thr
  complex*16                    :: e_nuc, zz, d, shift
  logical                       :: window_on, relax_on, thick, diverged, winok
  character*(16384)             :: write_buffer
  character*(16)                :: dv_why
  double precision              :: to_print(5,N_st)

  complex*16, allocatable       :: U(:,:), W(:,:), S_d(:,:)
  complex*8,  allocatable       :: S(:,:), q_s(:,:)
  complex*16, allocatable       :: h(:,:), sp(:,:), G(:,:), c_ref(:,:), u_ref(:,:), u_inp(:,:)
  complex*16, allocatable       :: A(:,:), B_(:,:), Y(:,:), T(:,:), Q(:,:), ev(:), lam(:), s2v(:)
  complex*16, allocatable       :: ysel(:,:), ysel_prev(:,:), lsel(:), s2sel(:)
  complex*16, allocatable       :: xr(:,:), u_best(:,:), l_best(:), s2_best(:), u_wr(:,:), w_wr(:,:), s_wr(:,:)
  double precision, allocatable :: res(:), res_prev(:), res_best(:), ov(:,:), ere(:), ov_best(:)
  logical, allocatable          :: fin(:), state_ok(:), s2_loose(:), im_bad(:), used(:), dup(:), div_st(:)
  integer, allocatable          :: iorder(:), sel(:), chosen(:), pass_of(:), n_high(:)
  complex*16                    :: sigma(N_st), e_ref_tot(N_st)

  ! cs_dav_sub_inv
  logical                       :: sub_inv, partial, force_full, sub_ok, stop_now
  integer                       :: nr, nc, n_yc, m_yc, n_full, n_part
  complex*16, allocatable       :: Yc(:,:), ev_c(:), ev_st(:)
  double precision, allocatable :: ov_prev(:)
  ! cs_dav_grow
  integer                       :: n_cycles_max, n_blocks
  logical                       :: can_grow
  ! cs_dav_sparse_h
  integer                       :: itermax_req

  double precision              :: dv_t(8), dv_tc(8), dv_w0
  integer                       :: n_hu

  logical, external             :: qp_stop, dv2_accept
  double precision, external    :: dbg_sf_ovh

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
  sub_inv = cs_dav_sub_inv .and. (.not. cs_harmonic_ritz)
  nc = 2*b
  e_nuc = dcmplx(dcos(theta_cs), -dsin(theta_cs)) * dcmplx(nuclear_repulsion, 0d0)

  call write_time(6)
  write(6,'(A)') ''
  write(6,'(A)') 'Davidson Diagonalization (cs_dav_2)'
  write(6,'(A)') '-----------------------------------'
  write(6,'(A)') ''
  if (cs_debug_state_following) print *, 'cs_dav_2: cs_debug_state_following is not supported, ignored'
  if (.not. cs_sf_hermitian_overlap) print *, 'cs_dav_2: the overlaps of the state following are Hermitian'

  ! Memory: U, W (complex*16) and S (complex*8) with ncol = (itermax-1)*b + 2*b
  ! columns (two blocks of work space for the Ritz vectors and the restart)
  nproc_target = nproc
  maxab = max(N_det_alpha_unique, N_det_beta_unique)+1
  itermax_req = itermax
  call resident_memory(rss)
  do
    ncol = (itermax-1)*b + 2*b
    r1 = 8.d0 * ( 2.d0*2.d0*dble(sze)*ncol            &! U, W
                + 1.d0*dble(sze)*ncol                 &! S
                + 2.d0*dble(sze)*(b + 5*N_st)         &! S_d, xr, u_best, u_ref, u_inp, u_wr
                + 2.d0*8.d0*dble(ncol)**2             &! h, sp, G, A, B_, Y, T + zggev
                + 2.d0*6.d0*dble(b)*N_det             &! u_t, v_t, s_t in H_S2_u_0
                + 0.5d0*maxab                         &
                + nproc_target*(1.d0*N_int*maxab + 3.5d0*maxab) ) / 1024.d0**3
    if (sub_inv) then
      ! LU factors of dv2_sub_inverse (one per group of states, at most N_st)
      r1 = r1 + 16.d0 * ( dble(N_st)*dble(ncol)**2 + 3.d0*dble(nc)*ncol ) / 1024.d0**3
    endif
    if (nproc_target == 0) then
      call check_mem(r1,irp_here)
      nproc_target = 1
      exit
    endif
    if (r1+rss < qp_max_mem) exit
    if (shc_stored) then
      ! The basis has the priority over the stored H (cs_dav_sparse_h)
      print *, 'cs_dav_sparse_h: stored H freed, memory needed by the basis'
      call cs_sparse_h_free
      call resident_memory(rss)
      cycle
    endif
    if (itermax > 3) then
      itermax = itermax - 1
    else
      nproc_target = nproc_target - 1
    endif
  enddo
  nthreads_davidson = nproc_target
  TOUCH nthreads_davidson
  mmax = (itermax-1)*b
  n_cycles_max = max(1,cs_dav_max_cycles)
  if (cs_dav_grow) then
    n_blocks = itermax-1
    can_grow = (n_blocks >= davidson_sze_max) .and. (sze/b > davidson_sze_max)
    call cs_dav_basis_info('set', n_blocks, can_grow)
    if (can_grow) n_cycles_max = min(n_cycles_max, dv2_grow_cycles)
  endif
  ncol = mmax + 2*b

  ! cs_dav_sparse_h: H stored if it fits with the whole basis
  if (cs_dav_sparse_h .and. (.not. shc_stored)) then
    if (itermax == itermax_req) then
      call cs_sparse_h_build(0.95d0*(qp_max_mem - r1 - rss))
    else
      print *, 'cs_dav_sparse_h: H not stored, the basis is already limited by the memory'
    endif
  endif

  call write_int(6,N_st,'Number of states')
  call write_int(6,b,'Number of states in diagonalization')
  call write_int(6,sze,'Number of determinants')
  call write_int(6,nproc_target,'Number of threads for diagonalization')
  call write_int(6,mmax,'Maximum size of the subspace')
  call write_double(6, r1, 'Memory(Gb)')
  if (cs_harmonic_ritz) print *, 'cs_dav_2: harmonic Ritz vectors around the energy of u_fix'
  if (sub_inv) print *, 'cs_dav_2: subspace problem solved by block inverse iteration (cs_dav_sub_inv)'
  if (cs_dav_sub_inv .and. cs_harmonic_ritz) print *, 'cs_dav_2: cs_dav_sub_inv ignored with cs_harmonic_ritz'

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
  if (cs_harmonic_ritz) then
    allocate(G(ncol,ncol))
  else
    allocate(G(1,1))
  endif
  allocate(Q(ncol,2*b), q_s(ncol,2*b), c_ref(ncol,N_st), ev(ncol), lam(ncol), s2v(ncol))
  allocate(ysel(ncol,b), ysel_prev(ncol,b), lsel(b), s2sel(b))
  allocate(u_ref(sze,N_st), u_inp(sze,N_st), xr(sze,N_st), u_best(sze,N_st), l_best(N_st), s2_best(N_st))
  allocate(res(b), res_prev(N_st), res_best(N_st), ov(ncol,N_st), ere(ncol))
  allocate(ov_best(N_st), div_st(N_st), n_high(N_st))
  allocate(fin(ncol), state_ok(ncol), s2_loose(ncol), im_bad(ncol), used(ncol), dup(ncol))
  allocate(iorder(ncol), sel(b), chosen(N_st), pass_of(N_st))
  allocate(ev_st(N_st), ov_prev(N_st))
  if (sub_inv) then
    allocate(Yc(ncol,nc), ev_c(nc))
  else
    allocate(Yc(1,1), ev_c(1))
  endif

  converged  = .False.
  force_full = .False.
  n_yc       = 0
  m_yc       = 0
  n_full     = 0
  n_part     = 0
  ev_st      = (0.d0,0.d0)
  ov_prev    = 0.d0
  window_on  = (cs_sf_window > 0.d0) .and. state_following
  relax_on   = cs_sf_guard .or. window_on .or. (cs_sf_s2_tol < 0.6d0)
  n_rej_s2   = 0
  n_rej_im   = 0
  n_rej_win  = 0
  n_thick    = 0
  n_best_rst = 0
  n_grace    = 0
  n_high     = 0
  ov_best    = 1.d0
  res_prev   = huge(1.d0)
  res_best   = huge(1.d0)
  dv_t = 0.d0
  n_hu = 0
  call wall_time(dv_w0)

  ! Guess: same random completion as the former Davidson. The non-zero vectors
  ! are kept with cs_dav_retry_ritz, cs_dav_recycle and cs_dav_grow
  ! ----------------------------------------------------
  do l = 1, N_st
    u_inp(1:sze,l) = u_in(1:sze,l)
  enddo
  do k=N_st+1,b
    if (cs_dav_retry_ritz .or. cs_dav_recycle .or. cs_dav_grow) then
      if (maxval(cdabs(u_in(1:sze,k))) > 0.d0) cycle
    endif
    do i=1,sze
      call random_number(r1)
      call random_number(r2)
      r1 = dsqrt(-2.d0*dlog(r1))
      r2 = dtwo_pi*r2
      u_in(i,k) = dcmplx(r1*dcos(r2),0d0) * u_in(i,k-N_st)
    enddo
    u_in(k,k) = u_in(k,k) + (10.d0,0d0)
  enddo

  ! References of the state following, normalized: u_fix (cs_sf_theta_ref),
  ! or the input vectors (cs_sf_fixed_ref, and the first cycle otherwise; then
  ! the Ritz vectors of the last restart)
  do l = 1, N_st
    if (cs_sf_theta_ref) then
      u_ref(1:sze,l) = u_fix(1:sze,l)
    else
      u_ref(1:sze,l) = u_in(1:sze,l)
    endif
    call normalize_complex(u_ref(1,l),sze)
  enddo

  ! Targets: Hermitian Rayleigh quotient of u_fix (cs_harmonic_ritz, cs_sf_window)
  sigma = (0.d0,0.d0)
  e_ref_tot = (0.d0,0.d0)
  if (cs_harmonic_ritz .or. window_on) then
    allocate(u_wr(sze,N_st), w_wr(sze,N_st), s_wr(sze,N_st))
    u_wr(1:sze,1:N_st) = u_fix(1:sze,1:N_st)
    call cs_h_s2_u(w_wr,s_wr,u_wr,N_st,sze)
    n_hu += N_st
    do l = 1, N_st
      sigma(l) = sum(dconjg(u_wr(1:sze,l)) * w_wr(1:sze,l)) / sum(dconjg(u_wr(1:sze,l)) * u_wr(1:sze,l))
      e_ref_tot(l) = sigma(l) + e_nuc
      if (cs_dav_debug) then
        write(6,'(A,I3,A,2F18.10,A,ES10.2)') ' DV window state', l, '  E_ref =', e_ref_tot(l), &
            '  half-width =', cs_sf_window
      endif
    enddo
    deallocate(u_wr, w_wr, s_wr)
  endif

  ! First basis: guess vectors, orthonormalized, with their H and S2 products
  do k = 1, b
    U(1:sze,k) = u_in(1:sze,k)
  enddo
  call ortho_qr_complex(U,size(U,1),sze,b)
  call dv_lap(dv_t, 1, dv_w0)
  call cs_h_s2_u(W,S_d,U,b,sze)
  n_hu += b
  do k = 1, b
    S(1:sze,k) = cmplx(real(dble(S_d(1:sze,k))), real(dimag(S_d(1:sze,k))))
  enddo
  call dv_lap(dv_t, 2, dv_w0)
  m = b
  call dv2_full_proj(U, W, S, S_d, sze, m, b, h, sp, G, size(h,1), cs_harmonic_ritz, u_ref, N_st, c_ref)
  call dv_lap(dv_t, 4, dv_w0)

  itertot = 0
  do while (.not. converged)
    itertot = itertot + 1
    ! The cycles cut by a restart from the best vectors are not counted
    if (itertot - n_best_rst > n_cycles_max) exit
    dv_tc = dv_t
    iter = 0
    diverged = .False.
    div_st   = .False.

    do
      iter = iter + 1

      ! cs_dav_sub_inv: block inverse iteration instead of the full zggev
      partial = sub_inv .and. (.not. force_full) .and. (m > 4*nc) .and. (n_yc == nc)
      if (partial .and. (.not. state_following)) partial = (mod(iter,dv2_sub_every) /= 0)
      force_full = .False.

      ! Subspace problem and selection of the Ritz vectors (ysel, b columns)
      ! --------------------------------------------------------------------
      if (.not. cs_harmonic_ritz) then

        if (partial) then
          call dv2_sub_inverse(m, h, size(h,1), nc, Yc, size(Yc,1), m_yc, ev_c, N_st, ev_st, &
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
          call dv2_zggev(A, B_, size(A,1), m, ev, Y, size(Y,1), fin, info)
        endif
        call dv2_ritz_values(m, nr, h, sp, size(h,1), Y, size(Y,1), lam, s2v, T, size(T,1))
        call dv2_filters(nr, lam, s2v, e_nuc, state_ok, s2_loose, im_bad)
        call dv_lap(dv_t, 5, dv_w0)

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
        ! never given to two states. The filters are relaxed pass by pass for
        ! the states left without a candidate.
        chosen = 0
        pass_of = 0
        used(1:nr) = .False.
        do p = 1, 5
          do
            best = -huge(1.d0)
            kbest = 0
            lbest = 0
            do l = 1, N_st
              if (chosen(l) /= 0) cycle
              do kk = 1, nr
                k = iorder(kk)
                if (used(k) .or. (.not. fin(k))) cycle
                winok = .True.
                if (window_on) winok = (cdabs(lam(k) + e_nuc - e_ref_tot(l)) <= cs_sf_window)
                if (.not. dv2_accept(p, state_ok(k), s2_loose(k), im_bad(k), winok)) cycle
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
          if ((p == 1) .and. (.not. relax_on)) then
            print *, 'cs_dav_2: no candidate passes the filters for some state; filters relaxed'
          endif
        enddo

        ! cs_dav_debug: candidate of maximum overlap without filter
        if (cs_dav_debug .and. state_following) then
          do l = 1, N_st
            best = -1.d0
            idx0 = 0
            do k = 1, nr
              if (.not. fin(k)) cycle
              if (any(chosen(1:N_st) == k) .and. (chosen(l) /= k)) cycle
              if (ov(k,l) > best) then
                best = ov(k,l)
                idx0 = k
              endif
            enddo
            if ((idx0 > 0) .and. (idx0 /= chosen(l))) then
              call dv2_why(idx0, l, lam, state_ok, im_bad, window_on, e_nuc, e_ref_tot, N_st, &
                  dv_why, n_rej_s2, n_rej_im, n_rej_win)
              write(6,'(A,I4,A,I3,A,I2,A,2F16.10,A,F8.5,A,A)') ' DV reject cyc', itertot,  &
                  ' it', iter, ' st', l, '  max-overlap E =', lam(idx0) + e_nuc,           &
                  '  |ov| =', ov(idx0,l), '  filters:', trim(dv_why)
              if (chosen(l) > 0) then
                write(6,'(A,I4,A,I3,A,I2,A,2F16.10,A,F8.5)') ' DV chosen cyc', itertot,   &
                    ' it', iter, ' st', l, '  E =', lam(chosen(l)) + e_nuc, '  |ov| =', ov(chosen(l),l)
              endif
            endif
          enddo
        endif

        if (sub_inv) then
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
        endif

        ! Order: the states, then the other vectors that pass the filters by
        ! increasing energy (distance to the states with cs_dav_sub_inv and state
        ! following), then the remaining ones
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

      else

        ! Harmonic Ritz vectors around sigma_l, one problem per state:
        ! V^H V y = mu V^H U y with V = (H - sigma) U, theta = sigma + mu
        !   V^H V = W^H W - conj(sigma) U^H W - sigma W^H U + |sigma|^2
        !   V^H U = W^H U - conj(sigma)
        quota  = (b - N_st) / N_st
        nextra = N_st
        do l = 1, N_st
          do j = 1, m
            do i = 1, m
              A(i,j)  = G(i,j) - dconjg(sigma(l))*h(i,j) - sigma(l)*dconjg(h(j,i))
              B_(i,j) = dconjg(h(j,i))
            enddo
            A(j,j)  = A(j,j) + dcmplx(cdabs(sigma(l))**2, 0.d0)
            B_(j,j) = B_(j,j) - dconjg(sigma(l))
          enddo
          call dv2_zggev(A, B_, size(A,1), m, ev, Y, size(Y,1), fin, info)
          call dv2_ritz_values(m, m, h, sp, size(h,1), Y, size(Y,1), lam, s2v, T, size(T,1))
          call dv2_filters(m, lam, s2v, e_nuc, state_ok, s2_loose, im_bad)
          call dv_lap(dv_t, 5, dv_w0)

          ! Candidates by increasing distance |mu| to the target
          do k = 1, m
            iorder(k) = k
            ere(k) = cdabs(ev(k))
            if (.not. fin(k)) ere(k) = huge(1.d0)
          enddo
          call dsort(ere, iorder, m)
          call zgemm('C','N', m, 1, m, (1.d0,0.d0), Y, size(Y,1), c_ref(1,l), size(c_ref,1), &
              (0.d0,0.d0), T, size(T,1))
          do k = 1, m
            ov(k,l) = cdabs(T(k,1))
            ! Not a copy of the vector already chosen for a previous state
            dup(k) = .False.
            do j = 1, l-1
              zz = sum(dconjg(ysel(1:m,j)) * Y(1:m,k))
              if (cdabs(zz) > 0.9d0) dup(k) = .True.
            enddo
          enddo

          chosen(l) = 0
          do p = 1, 5
            nnear = min(m, b)
            nacc = 0
            best = -huge(1.d0)
            do kk = 1, m
              k = iorder(kk)
              if ((.not. fin(k)) .or. dup(k)) cycle
              winok = .True.
              if (window_on) winok = (cdabs(lam(k) + e_nuc - e_ref_tot(l)) <= cs_sf_window)
              if (.not. dv2_accept(p, state_ok(k), s2_loose(k), im_bad(k), winok)) cycle
              nacc += 1
              if (nacc > nnear) exit
              if (state_following) then
                sc = ov(k,l)
              else
                sc = -dble(kk)
              endif
              if (sc > best) then
                best = sc
                chosen(l) = k
              endif
            enddo
            pass_of(l) = p
            if (chosen(l) > 0) exit
          enddo
          if (chosen(l) == 0) chosen(l) = iorder(1)

          if (cs_dav_debug .and. state_following) then
            best = -1.d0
            idx0 = 0
            do k = 1, m
              if ((.not. fin(k)) .or. dup(k)) cycle
              if (ov(k,l) > best) then
                best = ov(k,l)
                idx0 = k
              endif
            enddo
            if ((idx0 > 0) .and. (idx0 /= chosen(l))) then
              call dv2_why(idx0, l, lam, state_ok, im_bad, window_on, e_nuc, e_ref_tot, N_st, &
                  dv_why, n_rej_s2, n_rej_im, n_rej_win)
              write(6,'(A,I4,A,I3,A,I2,A,2F16.10,A,F8.5,A,A)') ' DV reject cyc', itertot,  &
                  ' it', iter, ' st', l, '  max-overlap E =', lam(idx0) + e_nuc,           &
                  '  |ov| =', ov(idx0,l), '  filters:', trim(dv_why)//' or far from sigma'
              write(6,'(A,I4,A,I3,A,I2,A,2F16.10,A,F8.5)') ' DV chosen cyc', itertot,     &
                  ' it', iter, ' st', l, '  E =', lam(chosen(l)) + e_nuc, '  |ov| =', ov(chosen(l),l)
            endif
          endif

          ysel(1:m,l) = Y(1:m,chosen(l))
          lsel(l)  = lam(chosen(l))
          s2sel(l) = s2v(chosen(l))

          ! Extra vectors of the block: next candidates closest to sigma_l
          j = quota
          if (l == 1) j = j + (b - N_st) - quota*N_st
          do kk = 1, m
            if (j == 0) exit
            k = iorder(kk)
            if ((k == chosen(l)) .or. (.not. fin(k)) .or. dup(k)) cycle
            nextra += 1
            ysel(1:m,nextra) = Y(1:m,k)
            lsel(nextra)  = lam(k)
            s2sel(nextra) = s2v(k)
            j = j - 1
          enddo
        enddo
        ! Fewer finite candidates than needed (small m): completed with random
        ! coefficients, orthonormalized at the restart or by the expansion
        do j = nextra+1, b
          do i = 1, m
            call random_number(r1)
            ysel(i,j) = dcmplx(r1-0.5d0, 0.d0)
          enddo
          zz = dcmplx(dsqrt(dble(sum(dconjg(ysel(1:m,j))*ysel(1:m,j)))), 0.d0)
          ysel(1:m,j) = ysel(1:m,j) / zz
          lsel(j)  = sum(dconjg(ysel(1:m,j)) * matmul(h(1:m,1:m), ysel(1:m,j)))
          s2sel(j) = sum(dconjg(ysel(1:m,j)) * matmul(sp(1:m,1:m), ysel(1:m,j)))
        enddo

      endif

      do l = 1, N_st
        if (pass_of(l) > 1) then
          write(6,'(A,I2,A,I2)') ' cs_dav_2: filters relaxed for state', l, ' : pass', pass_of(l)
        endif
      enddo
      call dv_lap(dv_t, 6, dv_w0)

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

      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k,d,shift)
      do k = 1, b
        shift = lsel(k)
        ! Harmonic Ritz: preconditioner centred on the target while the residual is large
        if (cs_harmonic_ritz .and. (k <= N_st)) then
          if (res_prev(k) > 1.d-3) shift = sigma(k)
        endif
        do i = 1, sze
          d = H_jj(i) - shift
          if (dabs(dble(d)) < 1.d-2) d = dcmplx(dsign(1.d-2, dble(d)), dimag(d))
          S_d(i,k) = (lsel(k) * U(i,m+k) - W(i,m+k)) / d
        enddo
      enddo
      !$OMP END PARALLEL DO

      do k = 1, N_st
        res(k) = sum(dble(S_d(1:sze,k))**2 + dimag(S_d(1:sze,k))**2)
        to_print(1,k) = dble(lsel(k) + e_nuc)
        to_print(2,k) = dimag(lsel(k) + e_nuc)
        to_print(3,k) = dble(s2sel(k))
        to_print(4,k) = dimag(s2sel(k))
        to_print(5,k) = res(k)
        res_prev(k) = res(k)
        ! Best Ritz vector of the state
        if (res(k) < res_best(k)) then
          res_best(k) = res(k)
          u_best(1:sze,k) = xr(1:sze,k)
          l_best(k)  = lsel(k)
          s2_best(k) = s2sel(k)
        endif
      enddo
      call dv_lap(dv_t, 7, dv_w0)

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

      ! cs_dav_sub_inv: full zggev in the same subspace before accepting the
      ! convergence and before a restart
      if (sub_inv .and. partial .and. (.not. stop_now) .and. (converged .or. (m + b > mmax))) then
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
      m_prev = m
      ysel_prev(1:m,1:b) = ysel(1:m,1:b)
      do k = 1, b
        U(1:sze,m+k) = S_d(1:sze,k)
      enddo
      call dv2_orthonormalize_block(U, size(U,1), sze, m, b)
      call dv_lap(dv_t, 1, dv_w0)

      call cs_h_s2_u(W(1,m+1),S_d,U(1,m+1),b,sze)
      n_hu += b
      do k = 1, b
        S(1:sze,m+k) = cmplx(real(dble(S_d(1:sze,k))), real(dimag(S_d(1:sze,k))))
      enddo
      call dv_lap(dv_t, 2, dv_w0)

      ! New columns and rows of U^H S2 U (S2 is Hermitian)
      m1 = m + b
      call zgemm('C','N', m1, b, sze, (1.d0,0.d0), U, size(U,1), S_d, size(S_d,1), &
          (0.d0,0.d0), sp(1,m+1), size(sp,1))
      do j = 1, m
        do i = m+1, m1
          sp(i,j) = dconjg(sp(j,i))
        enddo
      enddo
      call dv_lap(dv_t, 3, dv_w0)

      ! New columns and rows of U^H H U, W^H W and U^H u_ref
      call zgemm('C','N', m1, b, sze, (1.d0,0.d0), U, size(U,1), W(1,m+1), size(W,1), &
          (0.d0,0.d0), h(1,m+1), size(h,1))
      call zgemm('C','N', b, m, sze, (1.d0,0.d0), U(1,m+1), size(U,1), W, size(W,1), &
          (0.d0,0.d0), h(m+1,1), size(h,1))
      if (cs_harmonic_ritz) then
        call zgemm('C','N', m1, b, sze, (1.d0,0.d0), W, size(W,1), W(1,m+1), size(W,1), &
            (0.d0,0.d0), G(1,m+1), size(G,1))
        do j = 1, m
          do i = m+1, m1
            G(i,j) = dconjg(G(j,i))
          enddo
        enddo
      endif
      call zgemm('C','N', b, N_st, sze, (1.d0,0.d0), U(1,m+1), size(U,1), u_ref, size(u_ref,1), &
          (0.d0,0.d0), c_ref(m+1,1), size(c_ref,1))
      m = m1
      call dv_lap(dv_t, 4, dv_w0)

    enddo

    if (converged) exit

    ! Restart
    ! -------
    msub = m
    ! Ritz vectors of this cycle, returned if the Davidson stops here
    do k = 1, b
      u_in(1:sze,k) = U(1:sze,m+k)
      energies(k) = lsel(k)
      s2_out(k)   = s2sel(k)
    enddo
    ! Reference of the state following: the Ritz vectors of the last restart
    if (.not. (cs_sf_theta_ref .or. cs_sf_fixed_ref)) then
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
          if (cs_dav_debug) then
            write(6,'(A,I4,A,I2,A,ES10.2,A,ES10.2,A,F9.6,A,ES10.2)') ' DV2 best restart cyc', itertot, &
                ' st', l, '  residual', res(l), '  best', res_best(l), '  |<x|u_best>|', ov_best(l), &
                '  |E-E_best|', cdabs(lsel(l) - l_best(l))
          endif
        endif
      enddo
      n_grace = dv2_grace
      n_high  = 0
      call ortho_qr_complex(U,size(U,1),sze,b)
      call dv_lap(dv_t, 1, dv_w0)
      call cs_h_s2_u(W,S_d,U,b,sze)
      n_hu += b
      do k = 1, b
        S(1:sze,k) = cmplx(real(dble(S_d(1:sze,k))), real(dimag(S_d(1:sze,k))))
      enddo
      call dv_lap(dv_t, 2, dv_w0)
      nq = b
      thick = .False.
    else
      ! Change of basis in the subspace: Q = orthonormalized (ysel, previous
      ! ysel with cs_dav_thick_restart), U Q, W Q, S Q
      thick = cs_dav_thick_restart .and. (iter >= 2)
      nq = b
      Q(1:m,1:b) = ysel(1:m,1:b)
      if (thick) then
        Q(1:m,b+1:2*b) = (0.d0,0.d0)
        Q(1:m_prev,b+1:2*b) = ysel_prev(1:m_prev,1:b)
        nq = 2*b
        n_thick += 1
      endif
      call ortho_qr_complex(Q,size(Q,1),m,nq)
      q_s(1:m,1:nq) = cmplx(real(dble(Q(1:m,1:nq))), real(dimag(Q(1:m,1:nq))))
      call zgemm('N','N', sze, nq, m, (1.d0,0.d0), U, size(U,1), Q, size(Q,1), &
          (0.d0,0.d0), U(1,m+1), size(U,1))
      call zgemm('N','N', sze, nq, m, (1.d0,0.d0), W, size(W,1), Q, size(Q,1), &
          (0.d0,0.d0), W(1,m+1), size(W,1))
      call cgemm('N','N', sze, nq, m, (1.,0.), S, size(S,1), q_s, size(q_s,1), &
          (0.,0.), S(1,m+1), size(S,1))
      !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,k)
      do k = 1, nq
        do i = 1, sze
          U(i,k) = U(i,m+k)
          W(i,k) = W(i,m+k)
          S(i,k) = S(i,m+k)
        enddo
      enddo
      !$OMP END PARALLEL DO
    endif
    m = nq
    ! Projections recomputed in full (round-off of the incremental updates)
    call dv2_full_proj(U, W, S, S_d, sze, m, b, h, sp, G, size(h,1), cs_harmonic_ritz, u_ref, N_st, c_ref)
    call dv_lap(dv_t, 8, dv_w0)

    if (cs_dav_debug) then
      write(6,'(A,I4,A,I3,A,I5,A,L2,A,100ES10.2)') ' DV restart cyc', itertot, '  iterations', iter, &
          '  subspace', msub, '  thick', thick, '  residuals', (res(l), l=1,N_st)
      write(6,'(A,I4,A,8F9.1,A,F10.1)') ' DV time cyc', itertot,                                   &
          '  QR Hu S2proj Hproj eig follow resid restart (s):', dv_t(1:8) - dv_tc(1:8),            &
          '  total', sum(dv_t(1:8) - dv_tc(1:8))
      do l = 1, N_st
        write(6,'(A,I4,A,I2,A,F10.7)') ' DV restart cyc', itertot, ' st', l,                         &
            '  |<u|u_input>| =', dbg_sf_ovh(u_in(1,l), u_inp(1,l), sze)
        if (cs_sf_theta_ref) then
          write(6,'(A,I4,A,I2,A,F10.7)') ' DV restart cyc', itertot, ' st', l,                       &
              '  |<u|u_theta_ref>| =', dbg_sf_ovh(u_in(1,l), u_fix(1,l), sze)
        endif
      enddo
    endif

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

  if (cs_dav_debug) then
    write(6,'(A,I4,A,L2,A,I4,A,3I6)') ' DV end  cycles', min(itertot, n_cycles_max+n_best_rst), &
        '  converged', converged, '  thick restarts', n_thick,                                &
        '  max-overlap rejected by S2 / Im / window', n_rej_s2, n_rej_im, n_rej_win
    write(6,'(A,I4)') ' DV2 best restarts', n_best_rst
    if (sub_inv) write(6,'(A,I5,A,I5)') ' DV2 subspace problems: full zggev', n_full, '  inverse iteration', n_part
    call dv_lap(dv_t, 8, dv_w0)
    write(6,'(A,8F10.1,A,F11.1)') ' DV time end  QR Hu S2proj Hproj eig follow resid restart (s):', &
        dv_t(1:8), '  total', sum(dv_t(1:8))
    if (sum(dv_t(1:8)) > 0.d0) then
      write(6,'(A,8F6.1)') ' DV time end  (% of total)                                       ', &
          100.d0 * dv_t(1:8) / sum(dv_t(1:8))
    endif
    write(6,'(A,I8,A,F10.3)') ' DV time end  H|u> products', n_hu, '  s per product (Davidson total)', &
        sum(dv_t(1:8)) / dble(max(1,n_hu))
  endif

  write_buffer = '======'
  do i=1,N_st
    write_buffer = trim(write_buffer)//' ================ ================ ========== ========== =========='
  enddo
  write(6,'(A)') trim(write_buffer)
  write(6,'(A)') ''
  call write_time(6)

  deallocate(U, W, S, S_d, h, sp, G, A, B_, Y, T, Q, q_s, c_ref, ev, lam, s2v)
  deallocate(ysel, ysel_prev, lsel, s2sel, u_ref, u_inp, xr, u_best, l_best, s2_best)
  deallocate(res, res_prev, res_best, ov, ere, fin, state_ok, s2_loose, im_bad, used, dup)
  deallocate(ov_best, div_st, n_high)
  deallocate(iorder, sel, chosen, pass_of)
  deallocate(Yc, ev_c, ev_st, ov_prev)
  FREE nthreads_davidson
end


subroutine dv2_full_proj(U, W, S, S_d, sze, m, b, h, sp, G, ldh, harmonic, u_ref, N_st, c_ref)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: projections on the m first vectors of U: h = U^H W, sp = U^H S2 U
  ! (S converted to double precision by blocks of b columns in S_d),
  ! G = W^H W (harmonic Ritz vectors) and c_ref = U^H u_ref
  END_DOC
  integer, intent(in)       :: sze, m, b, ldh, N_st
  complex*16, intent(in)    :: U(sze,*), W(sze,*), u_ref(sze,N_st)
  complex*8,  intent(in)    :: S(sze,*)
  complex*16, intent(inout) :: S_d(sze,b), h(ldh,*), sp(ldh,*), G(ldh,*), c_ref(ldh,N_st)
  logical, intent(in)       :: harmonic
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
  if (harmonic) then
    call zgemm('C','N', m, m, sze, (1.d0,0.d0), W, sze, W, sze, (0.d0,0.d0), G, ldh)
  endif
  call zgemm('C','N', m, N_st, sze, (1.d0,0.d0), U, sze, u_ref, sze, (0.d0,0.d0), c_ref, ldh)
end


subroutine dv2_orthonormalize_block(U, ldu, sze, m, nb)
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


subroutine dv2_zggev(A, B, lda, n, ev, Y, ldy, fin, info)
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


subroutine dv2_sub_inverse(m, h, ldh, nc, Yc, ldyc, m_yc, ev_c, N_st, ev_st, follow, tol, ev, Y, ldy, fin, ok)
  implicit none
  BEGIN_DOC
  ! cs_dav_2 (cs_dav_sub_inv): nc eigenpairs of the subspace matrix h(m,m)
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
    call dv2_zggev(hs, bs, nc, nc, ev, ys, nc, fin, info)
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


subroutine dv2_ritz_values(m, nr, h, sp, ldh, Y, ldy, lam, s2v, T, ldt)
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


subroutine dv2_filters(m, lam, s2v, e_nuc, state_ok, s2_loose, im_bad)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: filters of the state following, as in the former Davidson:
  ! S2 (cs_sf_s2_tol with state following, 0.6 otherwise, only_expected_s2)
  ! and Im(E_total) > cs_sf_im_tol (cs_sf_guard)
  END_DOC
  integer, intent(in)     :: m
  complex*16, intent(in)  :: lam(m), s2v(m), e_nuc
  logical, intent(out)    :: state_ok(m), s2_loose(m), im_bad(m)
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
    im_bad(k) = cs_sf_guard .and. (dimag(lam(k) + e_nuc) > cs_sf_im_tol)
  enddo
end


logical function dv2_accept(p, state_ok, s2_loose, im_bad, winok)
  implicit none
  BEGIN_DOC
  ! cs_dav_2: filters of pass p of the state following. 1: S2, Im(E) and
  ! window; 2: without Im(E); 3: S2 only; 4: S2 widened to 0.6; 5: none
  END_DOC
  integer, intent(in) :: p
  logical, intent(in) :: state_ok, s2_loose, im_bad, winok

  select case (p)
    case (1)
      dv2_accept = state_ok .and. (.not. im_bad) .and. winok
    case (2)
      dv2_accept = state_ok .and. winok
    case (3)
      dv2_accept = state_ok
    case (4)
      dv2_accept = s2_loose
    case default
      dv2_accept = .True.
  end select
end


subroutine dv2_why(k, l, lam, state_ok, im_bad, window_on, e_nuc, e_ref_tot, N_st, why, n_s2, n_im, n_win)
  implicit none
  BEGIN_DOC
  ! cs_dav_debug in cs_dav_2: filters that rejected the candidate k of maximum
  ! overlap for the state l, and the counters of the DV end line
  END_DOC
  integer, intent(in)         :: k, l, N_st
  complex*16, intent(in)      :: lam(*), e_nuc, e_ref_tot(N_st)
  logical, intent(in)         :: state_ok(*), im_bad(*), window_on
  character*(16), intent(out) :: why
  integer, intent(inout)      :: n_s2, n_im, n_win

  why = ''
  if (.not. state_ok(k)) then
    why = trim(why)//' S2'
    n_s2 += 1
  endif
  if (im_bad(k)) then
    why = trim(why)//' Im'
    n_im += 1
  endif
  if (window_on) then
    if (cdabs(lam(k) + e_nuc - e_ref_tot(l)) > cs_sf_window) then
      why = trim(why)//' window'
      n_win += 1
    endif
  endif
end
