! Real natural orbitals of a complex wave function (programs save_natorb_cs and
! save_natorb_cap). In the cap module because cs depends on it.
!
! With C = a + i b, the Hermitian density is D(a,a) + D(b,b) + i [D(a,b) - D(b,a)];
! for real orbitals only its real part matters (the imaginary part is
! antisymmetric), and it is the average of the densities of Re(Psi) and
! Im(Psi): positive, trace N, independent of the phase of Psi (mode hermitian).
! The c-product density D(a,a) - D(b,b) (c_product) and the density of
! Re(Psi) (real_part) are kept for comparison.


subroutine natorb_complex_mode(dm_name, prog, mode)
  implicit none
  BEGIN_DOC
! Mode of get_one_e_dm_mo_real_complex from the name of the density matrix
! (cs_natorb_dm, cap_natorb_dm): 1 hermitian, 2 c_product, 3 real_part.
! Stops with a message for another name.
  END_DOC
  character*(*), intent(in)      :: dm_name, prog
  integer, intent(out)           :: mode

  select case (trim(dm_name))
    case ('hermitian')
      mode = 1
    case ('c_product')
      mode = 2
    case ('real_part')
      mode = 3
    case default
      print *, trim(prog)//': unknown density matrix ', trim(dm_name), &
               ' (hermitian, c_product or real_part)'
      stop 1
  end select
end


subroutine get_one_e_dm_mo_real_complex(psi_coef_c, vals, vals_t, mode, dm_r, w_im)
  use bitmasks
  implicit none
  BEGIN_DOC
! Spin-summed real one-body density matrix in the MO basis of the complex
! wave function psi_coef_c (on the current psi_det), normalized and averaged
! over the states with state_average_weight:
!   mode 1 (hermitian) : sum_ij Re(C_i^* C_j) <i|a^+_p a_q|j> / sum_i |C_i|^2
!   mode 2 (c_product) : sum_ij Re(C_i C_j)   <i|a^+_p a_q|j> / Re(sum_i C_i^2)
!   mode 3 (real_part) : sum_ij a_i a_j       <i|a^+_p a_q|j> / sum_i a_i^2
! vals, vals_t : psi_coef_c in the order of psi_bilinear_matrix and of its
! transpose (get_psi_bilinear_matrix_values_cs/_cap and transp).
! w_im(k) : weight of the imaginary part of state k, sum b^2 / sum |C|^2.
  END_DOC
  complex*16, intent(in)         :: psi_coef_c(N_det,N_states)
  complex*16, intent(in)         :: vals(N_det,N_states), vals_t(N_det,N_states)
  integer, intent(in)            :: mode
  double precision, intent(out)  :: dm_r(mo_num,mo_num)
  double precision, intent(out)  :: w_im(N_states)

  integer                        :: j,l,m,k_a,k_b
  integer                        :: occ(N_int*bit_kind_size,2)
  complex*16                     :: ck
  double precision               :: f, phase, nrm
  integer                        :: h1,h2,p1,p2, degree
  integer(bit_kind)              :: tmp_det(N_int,2), tmp_det2(N_int)
  integer                        :: exc(0:2,2),n_occ(2)
  integer                        :: krow, kcol, lrow, lcol
  double precision, allocatable  :: dm_st(:,:,:), tmp(:,:,:)

  PROVIDE psi_det psi_bilinear_matrix_rows psi_bilinear_matrix_transp_rows

  allocate(dm_st(mo_num,mo_num,N_states))

  dm_st = 0.d0
  !$OMP PARALLEL DEFAULT(NONE)                                        &
      !$OMP PRIVATE(j,k_a,k_b,l,m,occ,ck,f,phase,h1,h2,p1,p2,degree,exc, &
      !$OMP  tmp, n_occ, krow, kcol, lrow, lcol, tmp_det, tmp_det2)     &
      !$OMP SHARED(N_int,N_states,elec_alpha_num,elec_beta_num,dm_st,N_det, &
      !$OMP  mo_num,psi_bilinear_matrix_rows,psi_bilinear_matrix_columns,  &
      !$OMP  psi_bilinear_matrix_transp_rows, psi_bilinear_matrix_transp_columns, &
      !$OMP  psi_det_alpha_unique, psi_det_beta_unique, vals, vals_t, mode)
  allocate(tmp(mo_num,mo_num,N_states))

  ! alpha part: fixed beta string, single alpha excitations
  tmp = 0.d0
  !$OMP DO SCHEDULE(guided)
  do k_a=1,N_det
    krow = psi_bilinear_matrix_rows(k_a)
    kcol = psi_bilinear_matrix_columns(k_a)
    tmp_det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
    tmp_det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)
    call bitstring_to_list_ab(tmp_det, occ, n_occ, N_int)
    do m=1,N_states
      ck = vals(k_a,m)
      call natorb_complex_weight(mode, ck, ck, f)
      do l=1,elec_alpha_num
        j = occ(l,1)
        tmp(j,j,m) += f
      enddo
    enddo
    if (k_a == N_det) cycle
    l = k_a+1
    lrow = psi_bilinear_matrix_rows(l)
    lcol = psi_bilinear_matrix_columns(l)
    do while ( lcol == kcol )
      tmp_det2(:) = psi_det_alpha_unique(:, lrow)
      call get_excitation_degree_spin(tmp_det(1,1),tmp_det2,degree,N_int)
      if (degree == 1) then
        exc = 0
        call get_single_excitation_spin(tmp_det(1,1),tmp_det2,exc,phase,N_int)
        call decode_exc_spin(exc,h1,p1,h2,p2)
        do m=1,N_states
          call natorb_complex_weight(mode, vals(k_a,m), vals(l,m), f)
          tmp(h1,p1,m) += f * phase
          tmp(p1,h1,m) += f * phase
        enddo
      endif
      l = l+1
      if (l>N_det) exit
      lrow = psi_bilinear_matrix_rows(l)
      lcol = psi_bilinear_matrix_columns(l)
    enddo
  enddo
  !$OMP END DO NOWAIT
  !$OMP CRITICAL
  dm_st(:,:,:) = dm_st(:,:,:) + tmp(:,:,:)
  !$OMP END CRITICAL

  ! beta part: fixed alpha string, single beta excitations
  tmp = 0.d0
  !$OMP DO SCHEDULE(guided)
  do k_b=1,N_det
    krow = psi_bilinear_matrix_transp_rows(k_b)
    kcol = psi_bilinear_matrix_transp_columns(k_b)
    tmp_det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
    tmp_det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)
    call bitstring_to_list_ab(tmp_det, occ, n_occ, N_int)
    do m=1,N_states
      ck = vals_t(k_b,m)
      call natorb_complex_weight(mode, ck, ck, f)
      do l=1,elec_beta_num
        j = occ(l,2)
        tmp(j,j,m) += f
      enddo
    enddo
    if (k_b == N_det) cycle
    l = k_b+1
    lrow = psi_bilinear_matrix_transp_rows(l)
    lcol = psi_bilinear_matrix_transp_columns(l)
    do while ( lrow == krow )
      tmp_det2(:) = psi_det_beta_unique(:, lcol)
      call get_excitation_degree_spin(tmp_det(1,2),tmp_det2,degree,N_int)
      if (degree == 1) then
        exc = 0
        call get_single_excitation_spin(tmp_det(1,2),tmp_det2,exc,phase,N_int)
        call decode_exc_spin(exc,h1,p1,h2,p2)
        do m=1,N_states
          call natorb_complex_weight(mode, vals_t(k_b,m), vals_t(l,m), f)
          tmp(h1,p1,m) += f * phase
          tmp(p1,h1,m) += f * phase
        enddo
      endif
      l = l+1
      if (l>N_det) exit
      lrow = psi_bilinear_matrix_transp_rows(l)
      lcol = psi_bilinear_matrix_transp_columns(l)
    enddo
  enddo
  !$OMP END DO NOWAIT
  !$OMP CRITICAL
  dm_st(:,:,:) = dm_st(:,:,:) + tmp(:,:,:)
  !$OMP END CRITICAL
  deallocate(tmp)
  !$OMP END PARALLEL

  ! normalization of each state, then average over the states
  dm_r = 0.d0
  do m=1,N_states
    select case (mode)
      case (1)
        nrm = sum(cdabs(psi_coef_c(1:N_det,m))**2)
      case (2)
        nrm = dble(sum(psi_coef_c(1:N_det,m)**2))
      case default
        nrm = sum(dble(psi_coef_c(1:N_det,m))**2)
    end select
    w_im(m) = sum(dimag(psi_coef_c(1:N_det,m))**2) / sum(cdabs(psi_coef_c(1:N_det,m))**2)
    dm_r(:,:) = dm_r(:,:) + dm_st(:,:,m) * (state_average_weight(m) / nrm)
  enddo
  deallocate(dm_st)

end


subroutine natorb_complex_weight(mode, ci, cj, f)
  implicit none
  BEGIN_DOC
! Weight of the pair of coefficients (C_i, C_j) in the real density matrix of
! get_one_e_dm_mo_real_complex: Re(C_i^* C_j), Re(C_i C_j) or Re(C_i) Re(C_j).
  END_DOC
  integer, intent(in)            :: mode
  complex*16, intent(in)         :: ci, cj
  double precision, intent(out)  :: f
  select case (mode)
    case (1)
      f = dble(dconjg(ci)*cj)
    case (2)
      f = dble(ci*cj)
    case default
      f = dble(ci)*dble(cj)
  end select
end


subroutine natorb_complex_check_label(label, prog)
  implicit none
  BEGIN_DOC
! Stops with a message if label is not one of the MO labels accepted by qp_edit.
  END_DOC
  character*(*), intent(in)      :: label, prog
  select case (trim(label))
    case ('Guess','Orthonormalized','Canonical','Natural','Localized','MCSCF','None')
    case default
      print *, trim(prog)//': the label of the natural orbitals must be one of Guess, Orthonormalized, ', &
               'Canonical, Natural, Localized, MCSCF, None (MO labels accepted by qp_edit)'
      stop 1
  end select
end


subroutine natorb_complex_set_wf(n, det, coef)
  use bitmasks
  implicit none
  BEGIN_DOC
! Installs the n determinants of a saved complex wave function as psi_det.
! psi_coef (real part of coef) only fixes the array sizes of the bilinear
! providers; the density matrix uses the complex coefficients.
  END_DOC
  integer, intent(in)            :: n
  integer(bit_kind), intent(in)  :: det(N_int,2,n)
  complex*16, intent(in)         :: coef(n,N_states)
  integer                        :: i, m

  N_det = n
  if (psi_det_size < N_det) then
    psi_det_size = N_det
    TOUCH psi_det_size
  endif
  do i=1,n
    psi_det(:,:,i) = det(:,:,i)
  enddo
  do m=1,N_states
    do i=1,n
      psi_coef(i,m) = dble(coef(i,m))
    enddo
  enddo
  SOFT_TOUCH N_det psi_det psi_coef
end


subroutine natorb_complex_save(dm_r, w_im, dm_name, label, min_occ, scan_name, scan_val, n)
  implicit none
  BEGIN_DOC
! Prints the weight of Im(Psi), the trace and the extreme occupations of the
! real density matrix dm_r, diagonalizes it and saves its eigenvectors as the
! MOs (label), then the reference determinant. scan_name and scan_val (theta
! or eta of the saved wave function) and n (its number of determinants) are
! only printed.
  END_DOC
  double precision, intent(inout) :: dm_r(mo_num,mo_num)
  double precision, intent(in)    :: w_im(N_states), min_occ, scan_val
  character*(*), intent(in)       :: dm_name, scan_name
  character*(64), intent(in)      :: label
  integer, intent(in)             :: n
  double precision                :: tr
  integer                         :: i, m, n_neg
  double precision, allocatable   :: eigval(:), eigvec(:,:)

  tr = 0.d0
  do i=1,mo_num
    tr += dm_r(i,i)
  enddo
  write(*,'(A,A,A,A,A,ES16.8,A,I10)') ' Natural orbitals from the saved complex wave function (', &
      trim(dm_name), '): ', trim(scan_name), ' = ', scan_val, '   N_det = ', n
  do m=1,N_states
    write(*,'(A,I3,A,F12.8)') ' State ', m, '   weight of Im(Psi) = ', w_im(m)
  enddo
  write(*,'(A,F16.10,A,I6)') ' Trace of the density matrix = ', tr, '   electrons = ', elec_alpha_num+elec_beta_num

  ! True eigenvalues (the SVD below only gives their absolute values): they
  ! are the occupation numbers, negative only for a non-positive density
  allocate(eigval(mo_num), eigvec(mo_num,mo_num))
  call lapack_diag(eigval, eigvec, dm_r, mo_num, mo_num)
  n_neg = 0
  do i=1,mo_num
    if (eigval(i) < min_occ) n_neg += 1
  enddo
  write(*,'(A,F14.10,A,F14.10)') ' Occupations: max = ', maxval(eigval), '   min = ', minval(eigval)
  if (n_neg > 0) then
    write(*,'(A,I6,A,ES10.2)') ' Warning: ', n_neg, ' occupations lower than the minimum occupation ', min_occ
  endif
  deallocate(eigval, eigvec)

  call mo_as_svd_vectors_of_mo_matrix_eig(dm_r, size(dm_r,1), mo_num, mo_num, mo_occ, label)
  soft_touch mo_occ

  call nullify_small_elements(ao_num,mo_num,mo_coef,size(mo_coef,1),1.d-10)
  call orthonormalize_mos
  call save_mos
  call save_ref_determinant
end
