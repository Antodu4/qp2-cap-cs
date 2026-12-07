! Sparse CS Hamiltonian kept in memory for the complex Davidson (cs_dav_2 with
! cs_dav_sparse_h). The on-the-fly product H_S2_u_0_nstates_openmp_complex_cs
! computes all the matrix elements again at each call; here they are computed
! once per diagonalization:
!
!   v = e^{-i theta} [ H + (e^{-i theta}-1) T ] u       s = S2 u
!
! All the non-zero elements are kept in double precision (S2 elements: -1, 0
! or 1), so that the product is the same as the on-the-fly one, up to the
! round-off. The matrix is only stored if it fits in QP_MAXMEM together with
! the basis of the Davidson; otherwise the on-the-fly product is used. There is
! no limit on the number of determinants.
!
!   cs_sparse_h_build  stores the matrix if the memory allows it
!   cs_sparse_h_free   frees it (end of diagonalize_ci_cs, or memory needed by
!                      a larger basis)
!   cs_h_s2_u          product used by davidson_cs2_hjj


subroutine cs_sparse_h_free
  use sparse_h_cs_module
  implicit none
  BEGIN_DOC
  ! Frees the sparse CS Hamiltonian
  END_DOC
  if (allocated(shc_h_ptr))  deallocate(shc_h_ptr)
  if (allocated(shc_t_ptr))  deallocate(shc_t_ptr)
  if (allocated(shc_s_ptr))  deallocate(shc_s_ptr)
  if (allocated(shc_h_col))  deallocate(shc_h_col)
  if (allocated(shc_t_col))  deallocate(shc_t_col)
  if (allocated(shc_s_col))  deallocate(shc_s_col)
  if (allocated(shc_h_val))  deallocate(shc_h_val)
  if (allocated(shc_t_val))  deallocate(shc_t_val)
  if (allocated(shc_s_val))  deallocate(shc_s_val)
  if (allocated(shc_h_diag)) deallocate(shc_h_diag)
  if (allocated(shc_s_diag)) deallocate(shc_s_diag)
  shc_stored  = .False.
  shc_checked = .False.
  shc_n       = 0
end


subroutine cs_sparse_h_row(k_a, maxab, idx0, kcol_prev, singles_b0, n_singles_b0, buffer, idx, singles, doubles, &
      n_h, h_col, h_val, n_t, t_col, t_val, n_s, s_col, s_val)
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Non-zero off-diagonal elements of the row k_a (order of psi_bilinear_matrix):
  ! same enumeration as H_S2_u_0_nstates_openmp_work_complex_cs.
  !
  ! h : <k|H|l>, t : (e^{-i theta}-1) <k|T|l> (single excitations), s : <k|S2|l>
  !
  ! kcol_prev, singles_b0, n_singles_b0 : beta single excitations of the last
  ! column, reused when the next row has the same beta determinant (kcol_prev
  ! must be -1 at the first call). buffer, idx, singles, doubles : work arrays.
  END_DOC
  integer, intent(in)              :: k_a, maxab, idx0(maxab)
  integer, intent(inout)           :: kcol_prev, singles_b0(maxab), n_singles_b0
  integer(bit_kind), intent(inout) :: buffer(N_int,maxab)
  integer, intent(inout)           :: idx(maxab), singles(maxab), doubles(maxab)
  integer, intent(out)             :: n_h, n_t, n_s
  integer, intent(out)             :: h_col(*), t_col(*), s_col(*)
  double precision, intent(out)    :: h_val(*)
  complex*16, intent(out)          :: t_val(*)
  real, intent(out)                :: s_val(*)

  integer(bit_kind)                :: det(N_int,2), det2(N_int,2)
  integer                          :: krow, kcol, k_b, l_a, l_b, lrow, lcol, i, j, n
  integer                          :: n_singles, n_doubles
  double precision                 :: hij, sij
  complex*16                       :: tij

  n_h = 0
  n_t = 0
  n_s = 0

  krow = psi_bilinear_matrix_rows(k_a)
  kcol = psi_bilinear_matrix_columns(k_a)
  det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
  det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)

  ! Alpha/Beta double excitations
  ! -----------------------------
  if (kcol /= kcol_prev) then
    call get_all_spin_singles(psi_det_beta_unique, idx0, det(1,2), N_int, N_det_beta_unique, singles_b0, n_singles_b0)
    kcol_prev = kcol
  endif

  do i = 1, n_singles_b0
    lcol = singles_b0(i)
    det2(1:N_int,2) = psi_det_beta_unique(1:N_int,lcol)
    n = 0
    do l_a = psi_bilinear_matrix_columns_loc(lcol), psi_bilinear_matrix_columns_loc(lcol+1)-1
      n = n+1
      idx(n) = l_a
      buffer(1:N_int,n) = psi_det_alpha_unique(1:N_int,psi_bilinear_matrix_rows(l_a))
    enddo
    call get_all_spin_singles(buffer, idx, det(1,1), N_int, n, singles, n_singles)
    do j = 1, n_singles
      l_a = singles(j)
      det2(1:N_int,1) = psi_det_alpha_unique(1:N_int,psi_bilinear_matrix_rows(l_a))
      call i_H_j_double_alpha_beta(det, det2, N_int, hij)
      call get_s2(det, det2, N_int, sij)
      if (hij /= 0.d0) then
        n_h = n_h+1
        h_col(n_h) = l_a
        h_val(n_h) = hij
      endif
      if (sij /= 0.d0) then
        n_s = n_s+1
        s_col(n_s) = l_a
        s_val(n_s) = real(sij)
      endif
    enddo
  enddo

  ! Single and double alpha excitations
  ! -----------------------------------
  n = 0
  do l_a = psi_bilinear_matrix_columns_loc(kcol), psi_bilinear_matrix_columns_loc(kcol+1)-1
    n = n+1
    idx(n) = l_a
    buffer(1:N_int,n) = psi_det_alpha_unique(1:N_int,psi_bilinear_matrix_rows(l_a))
  enddo
  call get_all_spin_singles_and_doubles(buffer, idx, det(1,1), N_int, n, singles, doubles, n_singles, n_doubles)

  det2(1:N_int,2) = det(1:N_int,2)
  do j = 1, n_singles
    l_a = singles(j)
    det2(1:N_int,1) = psi_det_alpha_unique(1:N_int,psi_bilinear_matrix_rows(l_a))
    call i_h_j_single_spin(det, det2, N_int, 1, hij)
    call i_T_j_single_spin_cs(det, det2, N_int, 1, tij)
    if (hij /= 0.d0) then
      n_h = n_h+1
      h_col(n_h) = l_a
      h_val(n_h) = hij
    endif
    if (tij /= (0.d0,0.d0)) then
      n_t = n_t+1
      t_col(n_t) = l_a
      t_val(n_t) = tij
    endif
  enddo
  do j = 1, n_doubles
    l_a = doubles(j)
    lrow = psi_bilinear_matrix_rows(l_a)
    call i_H_j_double_spin(det(1,1), psi_det_alpha_unique(1,lrow), N_int, hij)
    if (hij /= 0.d0) then
      n_h = n_h+1
      h_col(n_h) = l_a
      h_val(n_h) = hij
    endif
  enddo

  ! Single and double beta excitations
  ! ----------------------------------
  n = 0
  do l_b = psi_bilinear_matrix_transp_rows_loc(krow), psi_bilinear_matrix_transp_rows_loc(krow+1)-1
    n = n+1
    idx(n) = l_b
    buffer(1:N_int,n) = psi_det_beta_unique(1:N_int,psi_bilinear_matrix_transp_columns(l_b))
  enddo
  call get_all_spin_singles_and_doubles(buffer, idx, det(1,2), N_int, n, singles, doubles, n_singles, n_doubles)

  det2(1:N_int,1) = det(1:N_int,1)
  do j = 1, n_singles
    l_b = singles(j)
    l_a = psi_bilinear_matrix_transp_order(l_b)
    det2(1:N_int,2) = psi_det_beta_unique(1:N_int,psi_bilinear_matrix_transp_columns(l_b))
    call i_h_j_single_spin(det, det2, N_int, 2, hij)
    call i_T_j_single_spin_cs(det, det2, N_int, 2, tij)
    if (hij /= 0.d0) then
      n_h = n_h+1
      h_col(n_h) = l_a
      h_val(n_h) = hij
    endif
    if (tij /= (0.d0,0.d0)) then
      n_t = n_t+1
      t_col(n_t) = l_a
      t_val(n_t) = tij
    endif
  enddo
  do j = 1, n_doubles
    l_b = doubles(j)
    l_a = psi_bilinear_matrix_transp_order(l_b)
    lcol = psi_bilinear_matrix_transp_columns(l_b)
    call i_H_j_double_spin(det(1,2), psi_det_beta_unique(1,lcol), N_int, hij)
    if (hij /= 0.d0) then
      n_h = n_h+1
      h_col(n_h) = l_a
      h_val(n_h) = hij
    endif
  enddo
end


subroutine cs_sparse_h_build(mem_free)
  use bitmasks
  use sparse_h_cs_module
  implicit none
  BEGIN_DOC
  ! Stores the sparse CS Hamiltonian on psi_det at theta_cs if it needs less than
  ! mem_free (GB). Three steps: size estimated on at most n_sample rows, exact
  ! number of elements of each row, then the elements. shc_stored tells if the
  ! matrix is stored.
  END_DOC
  double precision, intent(in)   :: mem_free

  integer, parameter             :: n_sample = 2000
  integer                        :: maxab, maxrow, istep, ipass, i, k_a, n_h, n_t, n_s, kcol_prev, n_singles_b0
  integer*8                      :: p, sum_h, sum_t, sum_s, n_rows
  integer, allocatable           :: idx0(:), idx(:), singles(:), doubles(:), singles_b0(:)
  integer, allocatable           :: h_col(:), t_col(:), s_col(:), cnt(:,:)
  integer(bit_kind), allocatable :: buffer(:,:)
  integer(bit_kind)              :: det(N_int,2)
  double precision, allocatable  :: h_val(:)
  complex*16, allocatable        :: t_val(:)
  real, allocatable              :: s_val(:)
  double precision               :: mem, x, na, nb, nm, t0, t1
  double precision, external     :: diag_H_mat_elem, diag_S_mat_elem
  complex*16, external           :: diag_H_mat_elem_cs

  call cs_sparse_h_free
  call wall_time(t0)

  PROVIDE ref_bitmask_energy mo_two_e_integrals_in_map mo_kinetic_integrals theta_cs nthreads_davidson
  PROVIDE psi_bilinear_matrix_rows psi_bilinear_matrix_columns psi_bilinear_matrix_columns_loc
  PROVIDE psi_bilinear_matrix_transp_rows_loc psi_bilinear_matrix_transp_columns psi_bilinear_matrix_transp_order
  PROVIDE psi_det_alpha_unique psi_det_beta_unique

  maxab = max(N_det_alpha_unique, N_det_beta_unique)+1
  allocate(idx0(maxab))
  do i = 1, maxab
    idx0(i) = i
  enddo

  ! Largest number of single and double excitations of a determinant
  na = dble(elec_alpha_num)
  nb = dble(elec_beta_num)
  nm = dble(mo_num)
  x = na*nm + nb*nm + na*nm*nb*nm + (na*nm)**2 + (nb*nm)**2
  maxrow = int(min(x, dble(N_det))) + 1

  ! ipass = 1 : estimate, 2 : size of each row
  allocate(cnt(3,N_det))
  do ipass = 1, 2
    istep = 1
    if (ipass == 1) istep = max(1, N_det/n_sample)
    sum_h  = 0_8
    sum_t  = 0_8
    sum_s  = 0_8
    n_rows = 0_8
    !$OMP PARALLEL DEFAULT(SHARED) NUM_THREADS(nthreads_davidson)                                  &
        !$OMP PRIVATE(k_a,n_h,n_t,n_s,kcol_prev,n_singles_b0,idx,singles,doubles,singles_b0,buffer, &
        !$OMP         h_col,t_col,s_col,h_val,t_val,s_val)                                          &
        !$OMP REDUCTION(+:sum_h,sum_t,sum_s,n_rows)
    allocate(idx(maxab), singles(maxab), doubles(maxab), singles_b0(maxab), buffer(N_int,maxab))
    allocate(h_col(maxrow), t_col(maxrow), s_col(maxrow), h_val(maxrow), t_val(maxrow), s_val(maxrow))
    kcol_prev = -1
    !$OMP DO SCHEDULE(dynamic,64)
    do k_a = 1, N_det, istep
      call cs_sparse_h_row(k_a, maxab, idx0, kcol_prev, singles_b0, n_singles_b0, buffer, idx, singles, doubles, &
          n_h, h_col, h_val, n_t, t_col, t_val, n_s, s_col, s_val)
      cnt(1,k_a) = n_h
      cnt(2,k_a) = n_t
      cnt(3,k_a) = n_s
      sum_h  = sum_h + n_h
      sum_t  = sum_t + n_t
      sum_s  = sum_s + n_s
      n_rows = n_rows + 1_8
    enddo
    !$OMP END DO
    deallocate(idx, singles, doubles, singles_b0, buffer, h_col, t_col, s_col, h_val, t_val, s_val)
    !$OMP END PARALLEL

    x = dble(N_det) / dble(n_rows)
    mem = ( x * (12.d0*dble(sum_h) + 20.d0*dble(sum_t) + 8.d0*dble(sum_s)) + 60.d0*dble(N_det) ) / 1024.d0**3
    if (mem > mem_free) then
      write(6,'(A,F9.1,A,F9.1,A)') ' cs_dav_sparse_h: H not stored,', mem, ' GB needed,', max(0.d0,mem_free), &
          ' GB available; H|u> computed on the fly'
      deallocate(cnt, idx0)
      return
    endif
  enddo

  allocate(shc_h_ptr(N_det+1), shc_t_ptr(N_det+1), shc_s_ptr(N_det+1))
  shc_h_ptr(1) = 1_8
  shc_t_ptr(1) = 1_8
  shc_s_ptr(1) = 1_8
  do i = 1, N_det
    shc_h_ptr(i+1) = shc_h_ptr(i) + cnt(1,i)
    shc_t_ptr(i+1) = shc_t_ptr(i) + cnt(2,i)
    shc_s_ptr(i+1) = shc_s_ptr(i) + cnt(3,i)
  enddo
  deallocate(cnt)
  allocate(shc_h_col(sum_h+1_8), shc_h_val(sum_h+1_8))
  allocate(shc_t_col(sum_t+1_8), shc_t_val(sum_t+1_8))
  allocate(shc_s_col(sum_s+1_8), shc_s_val(sum_s+1_8))
  allocate(shc_h_diag(N_det), shc_s_diag(N_det))

  !$OMP PARALLEL DEFAULT(SHARED) NUM_THREADS(nthreads_davidson)                                  &
      !$OMP PRIVATE(k_a,i,p,n_h,n_t,n_s,kcol_prev,n_singles_b0,idx,singles,doubles,singles_b0,    &
      !$OMP         buffer,h_col,t_col,s_col,h_val,t_val,s_val,det)
  allocate(idx(maxab), singles(maxab), doubles(maxab), singles_b0(maxab), buffer(N_int,maxab))
  allocate(h_col(maxrow), t_col(maxrow), s_col(maxrow), h_val(maxrow), t_val(maxrow), s_val(maxrow))
  kcol_prev = -1
  !$OMP DO SCHEDULE(dynamic,64)
  do k_a = 1, N_det
    call cs_sparse_h_row(k_a, maxab, idx0, kcol_prev, singles_b0, n_singles_b0, buffer, idx, singles, doubles, &
        n_h, h_col, h_val, n_t, t_col, t_val, n_s, s_col, s_val)
    p = shc_h_ptr(k_a) - 1_8
    do i = 1, n_h
      shc_h_col(p+i) = h_col(i)
      shc_h_val(p+i) = h_val(i)
    enddo
    p = shc_t_ptr(k_a) - 1_8
    do i = 1, n_t
      shc_t_col(p+i) = t_col(i)
      shc_t_val(p+i) = t_val(i)
    enddo
    p = shc_s_ptr(k_a) - 1_8
    do i = 1, n_s
      shc_s_col(p+i) = s_col(i)
      shc_s_val(p+i) = s_val(i)
    enddo
    det(1:N_int,1) = psi_det_alpha_unique(1:N_int,psi_bilinear_matrix_rows(k_a))
    det(1:N_int,2) = psi_det_beta_unique (1:N_int,psi_bilinear_matrix_columns(k_a))
    shc_h_diag(k_a) = dcmplx(diag_H_mat_elem(det,N_int),0.d0) + diag_H_mat_elem_cs(det,N_int)
    shc_s_diag(k_a) = diag_S_mat_elem(det,N_int)
  enddo
  !$OMP END DO
  deallocate(idx, singles, doubles, singles_b0, buffer, h_col, t_col, s_col, h_val, t_val, s_val)
  !$OMP END PARALLEL
  deallocate(idx0)

  shc_n       = N_det
  shc_stored  = .True.
  shc_checked = .False.
  call wall_time(t1)
  write(6,'(A,F9.1,A,F8.1,A,F8.1,A)') ' cs_dav_sparse_h: H stored,', mem, ' GB,', dble(sum_h)/dble(N_det), &
      ' elements per determinant, built in', t1-t0, ' s'
end


subroutine cs_sparse_h_s2_u(v_0, s_0, u_0, N_st, sze)
  use sparse_h_cs_module
  implicit none
  BEGIN_DOC
  ! v_0 = H_CS u_0 and s_0 = S2 u_0 with the stored matrix. Same arguments and
  ! same order of the determinants (psi_det) as H_S2_u_0_nstates_openmp_complex_cs.
  END_DOC
  integer, intent(in)       :: N_st, sze
  complex*16, intent(inout) :: v_0(sze,N_st), s_0(sze,N_st), u_0(sze,N_st)
  complex*16, allocatable   :: u_t(:,:), v_t(:,:), s_t(:,:), v(:), s(:)
  complex*16                :: e_itheta, tij
  double precision          :: hij
  integer                   :: i, j, k, l
  integer*8                 :: p

  ! Only used in the OpenMP directive, which IRPF90 does not read
  PROVIDE nthreads_davidson

  e_itheta = dcmplx(dcos(theta_cs), -dsin(theta_cs))
  allocate(u_t(N_st,sze), v_t(N_st,sze), s_t(N_st,sze))

  do k = 1, N_st
    call cdset_order(u_0(1,k), psi_bilinear_matrix_order, sze)
  enddo
  call cdtranspose(u_0, size(u_0,1), u_t, size(u_t,1), sze, N_st)

  !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i,j,l,p,hij,tij,v,s) NUM_THREADS(nthreads_davidson)
  allocate(v(N_st), s(N_st))
  !$OMP DO SCHEDULE(dynamic,64)
  do i = 1, sze
    do l = 1, N_st
      v(l) = shc_h_diag(i) * u_t(l,i)
      s(l) = shc_s_diag(i) * u_t(l,i)
    enddo
    do p = shc_h_ptr(i), shc_h_ptr(i+1)-1_8
      j   = shc_h_col(p)
      hij = shc_h_val(p)
      do l = 1, N_st
        v(l) = v(l) + hij * u_t(l,j)
      enddo
    enddo
    do p = shc_t_ptr(i), shc_t_ptr(i+1)-1_8
      j   = shc_t_col(p)
      tij = shc_t_val(p)
      do l = 1, N_st
        v(l) = v(l) + tij * u_t(l,j)
      enddo
    enddo
    do p = shc_s_ptr(i), shc_s_ptr(i+1)-1_8
      j   = shc_s_col(p)
      hij = dble(shc_s_val(p))
      do l = 1, N_st
        s(l) = s(l) + hij * u_t(l,j)
      enddo
    enddo
    do l = 1, N_st
      v_t(l,i) = e_itheta * v(l)
      s_t(l,i) = s(l)
    enddo
  enddo
  !$OMP END DO
  deallocate(v, s)
  !$OMP END PARALLEL
  deallocate(u_t)

  call cdtranspose(v_t, size(v_t,1), v_0, size(v_0,1), N_st, sze)
  call cdtranspose(s_t, size(s_t,1), s_0, size(s_0,1), N_st, sze)
  deallocate(v_t, s_t)

  do k = 1, N_st
    call cdset_order(v_0(1,k), psi_bilinear_matrix_order_reverse, sze)
    call cdset_order(s_0(1,k), psi_bilinear_matrix_order_reverse, sze)
    call cdset_order(u_0(1,k), psi_bilinear_matrix_order_reverse, sze)
  enddo
end


subroutine cs_h_s2_u(v_0, s_0, u_0, N_st, sze)
  use sparse_h_cs_module
  implicit none
  BEGIN_DOC
  ! Product v_0 = H_CS u_0, s_0 = S2 u_0 of davidson_cs2_hjj: stored matrix if
  ! there is one (cs_dav_sparse_h), on-the-fly product otherwise.
  !
  ! With cs_dav_debug, the first product with the stored matrix is compared with
  ! the on-the-fly one.
  END_DOC
  integer, intent(in)       :: N_st, sze
  complex*16, intent(inout) :: v_0(sze,N_st), s_0(sze,N_st), u_0(sze,N_st)
  complex*16, allocatable   :: v_1(:,:), s_1(:,:)
  double precision          :: t0, t1, t2

  if (.not. (shc_stored .and. (shc_n == sze))) then
    call H_S2_u_0_nstates_openmp_complex_cs(v_0, s_0, u_0, N_st, sze)
    return
  endif

  call wall_time(t0)
  call cs_sparse_h_s2_u(v_0, s_0, u_0, N_st, sze)
  if (cs_dav_debug .and. (.not. shc_checked)) then
    call wall_time(t1)
    allocate(v_1(sze,N_st), s_1(sze,N_st))
    call H_S2_u_0_nstates_openmp_complex_cs(v_1, s_1, u_0, N_st, sze)
    call wall_time(t2)
    write(6,'(A,ES10.2,A,ES10.2,A,F9.2,A,F9.2,A)') ' DV sparse H check: max |dHu|', maxval(cdabs(v_0-v_1)), &
        '  max |dS2u|', maxval(cdabs(s_0-s_1)), '  time stored', t1-t0, ' s, on the fly', t2-t1, ' s'
    deallocate(v_1, s_1)
  endif
  shc_checked = .True.
end
