! Real natural orbitals of a complex wave function (programs save_natorb_cs and
! save_natorb_cap). In the cap module because cs depends on it.
!
! With C = a + i b, the Hermitian density is D(a,a) + D(b,b) + i [D(a,b) - D(b,a)];
! for real orbitals only its real part matters (the imaginary part is
! antisymmetric), and it is the average of the densities of Re(Psi) and
! Im(Psi): positive, trace N, independent of the phase of Psi (mode hermitian).
! The c-product density D(a,a) - D(b,b) (c_product) is kept for comparison.


subroutine natorb_complex_mode(dm_name, prog, mode)
  implicit none
  BEGIN_DOC
! Mode of get_one_e_dm_mo_real_complex from the name of the density matrix
! (cs_natorb_dm, cap_natorb_dm): 1 hermitian, 2 c_product.
! Stops with a message for another name.
  END_DOC
  character*(*), intent(in)      :: dm_name, prog
  integer, intent(out)           :: mode

  select case (trim(dm_name))
    case ('hermitian')
      mode = 1
    case ('c_product')
      mode = 2
    case default
      print *, trim(prog)//': unknown density matrix ', trim(dm_name), &
               ' (hermitian or c_product)'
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
      case default
        nrm = dble(sum(psi_coef_c(1:N_det,m)**2))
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
! get_one_e_dm_mo_real_complex: Re(C_i^* C_j) (mode 1) or Re(C_i C_j) (mode 2).
  END_DOC
  integer, intent(in)            :: mode
  complex*16, intent(in)         :: ci, cj
  double precision, intent(out)  :: f
  select case (mode)
    case (1)
      f = dble(dconjg(ci)*cj)
    case default
      f = dble(ci*cj)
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


! ------------------------------------------------------------------------------
! complex_svd (save_natorb_cs, cs_natorb_diag complex_svd): real orbitals from
! ONE singular value decomposition of the complex natural orbitals weighted by
! a power of their occupation. With gamma = V diag(n) V^+ (Hermitian density,
! V unitary) and B = V diag(n^(p/2)), the left singular vectors of the real
! matrix M = [Re B, Im B] are orthonormal by construction (no
! re-orthonormalization) and are the eigenvectors of M M^T = Re(gamma^p):
! p = 1 gives real_dm (Re gamma); a larger p favours the most occupied complex
! natural orbitals.
! ------------------------------------------------------------------------------

subroutine natorb_complex_weight_c(mode, ci, cj, f)
  implicit none
  BEGIN_DOC
! Weight of the pair of coefficients (C_i, C_j) in the complex density matrix
! of get_one_e_dm_mo_complex: C_i^* C_j (mode 1, hermitian) or C_i C_j (mode 2,
! c_product).
  END_DOC
  integer, intent(in)            :: mode
  complex*16, intent(in)         :: ci, cj
  complex*16, intent(out)        :: f
  if (mode == 1) then
    f = dconjg(ci)*cj
  else
    f = ci*cj
  endif
end


subroutine get_one_e_dm_mo_complex(psi_coef_c, vals, vals_t, mode, dm_c, w_im)
  use bitmasks
  implicit none
  BEGIN_DOC
! Spin-summed complex one-body density matrix in the MO basis of the complex
! wave function psi_coef_c (on the current psi_det), normalized so that its
! trace is the number of electrons, and averaged over the states with
! state_average_weight:
!   mode 1 (hermitian) : sum_ij C_i^* C_j <i|a^+_p a_q|j> / sum_i |C_i|^2  (Hermitian)
!   mode 2 (c_product) : sum_ij C_i C_j   <i|a^+_p a_q|j> / sum_i C_i^2    (complex symmetric)
! Its real part is the matrix of get_one_e_dm_mo_real_complex (same mode).
! vals, vals_t : psi_coef_c in the order of psi_bilinear_matrix and of its
! transpose (get_psi_bilinear_matrix_values_cs/_cap and transp).
! w_im(k) : weight of the imaginary part of state k, sum b^2 / sum |C|^2.
  END_DOC
  complex*16, intent(in)         :: psi_coef_c(N_det,N_states)
  complex*16, intent(in)         :: vals(N_det,N_states), vals_t(N_det,N_states)
  integer, intent(in)            :: mode
  complex*16, intent(out)        :: dm_c(mo_num,mo_num)
  double precision, intent(out)  :: w_im(N_states)

  integer                        :: j,l,m,k_a,k_b
  integer                        :: occ(N_int*bit_kind_size,2)
  complex*16                     :: ck, f, nrm
  double precision               :: phase
  integer                        :: h1,h2,p1,p2, degree
  integer(bit_kind)              :: tmp_det(N_int,2), tmp_det2(N_int)
  integer                        :: exc(0:2,2),n_occ(2)
  integer                        :: krow, kcol, lrow, lcol
  complex*16, allocatable        :: dm_st(:,:,:), tmp(:,:,:)

  PROVIDE psi_det psi_bilinear_matrix_rows psi_bilinear_matrix_transp_rows

  if (mode /= 1 .and. mode /= 2) then
    print *, irp_here, ': complex density only for hermitian (1) or c_product (2), mode = ', mode
    stop 1
  endif

  allocate(dm_st(mo_num,mo_num,N_states))

  dm_st = (0.d0,0.d0)
  !$OMP PARALLEL DEFAULT(NONE)                                        &
      !$OMP PRIVATE(j,k_a,k_b,l,m,occ,ck,f,phase,h1,h2,p1,p2,degree,exc, &
      !$OMP  tmp, n_occ, krow, kcol, lrow, lcol, tmp_det, tmp_det2)     &
      !$OMP SHARED(N_int,N_states,elec_alpha_num,elec_beta_num,dm_st,N_det, &
      !$OMP  mo_num,psi_bilinear_matrix_rows,psi_bilinear_matrix_columns,  &
      !$OMP  psi_bilinear_matrix_transp_rows, psi_bilinear_matrix_transp_columns, &
      !$OMP  psi_det_alpha_unique, psi_det_beta_unique, vals, vals_t, mode)
  allocate(tmp(mo_num,mo_num,N_states))

  ! alpha part: fixed beta string, single alpha excitations. For the pair
  ! (k,l) with |l> = a^+_p1 a_h1 |k> (times phase), the element (h1,p1)
  ! gets w(C_k,C_l) and the element (p1,h1) gets w(C_l,C_k)
  tmp = (0.d0,0.d0)
  !$OMP DO SCHEDULE(guided)
  do k_a=1,N_det
    krow = psi_bilinear_matrix_rows(k_a)
    kcol = psi_bilinear_matrix_columns(k_a)
    tmp_det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
    tmp_det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)
    call bitstring_to_list_ab(tmp_det, occ, n_occ, N_int)
    do m=1,N_states
      ck = vals(k_a,m)
      call natorb_complex_weight_c(mode, ck, ck, f)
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
          call natorb_complex_weight_c(mode, vals(k_a,m), vals(l,m), f)
          tmp(h1,p1,m) += f * phase
          call natorb_complex_weight_c(mode, vals(l,m), vals(k_a,m), f)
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
  tmp = (0.d0,0.d0)
  !$OMP DO SCHEDULE(guided)
  do k_b=1,N_det
    krow = psi_bilinear_matrix_transp_rows(k_b)
    kcol = psi_bilinear_matrix_transp_columns(k_b)
    tmp_det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
    tmp_det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)
    call bitstring_to_list_ab(tmp_det, occ, n_occ, N_int)
    do m=1,N_states
      ck = vals_t(k_b,m)
      call natorb_complex_weight_c(mode, ck, ck, f)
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
          call natorb_complex_weight_c(mode, vals_t(k_b,m), vals_t(l,m), f)
          tmp(h1,p1,m) += f * phase
          call natorb_complex_weight_c(mode, vals_t(l,m), vals_t(k_b,m), f)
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
  dm_c = (0.d0,0.d0)
  do m=1,N_states
    if (mode == 1) then
      nrm = dcmplx(sum(cdabs(psi_coef_c(1:N_det,m))**2), 0.d0)
    else
      nrm = sum(psi_coef_c(1:N_det,m)**2)
    endif
    w_im(m) = sum(dimag(psi_coef_c(1:N_det,m))**2) / sum(cdabs(psi_coef_c(1:N_det,m))**2)
    dm_c(:,:) = dm_c(:,:) + dm_st(:,:,m) * (state_average_weight(m) / nrm)
  enddo
  deallocate(dm_st)

end


subroutine natorb_complex_svd_weighted(dm_c, p, R, sig2, occ)
  implicit none
  BEGIN_DOC
! Real orthonormal orbitals R (columns, in the current MO basis) from the
! Hermitian complex density dm_c, by one singular value decomposition:
!   dm_c = V diag(n) V^+  (zheev; n clipped at 0, a density being positive),
!   B = V diag(n^(p/2)),  M = [Re B, Im B]  (mo_num x 2 mo_num, real),
!   M = R diag(sigma) W^T : R are the left singular vectors.
! M M^T = Re(B B^+) = Re(dm_c^p), so R are its eigenvectors and sigma^2 its
! eigenvalues (sig2), sorted by decreasing value. R is orthonormal by
! construction and independent of the phases of the columns of V.
! p = 1 : R are the eigenvectors of Re(dm_c), as real_dm. Without weight
! (p = 0) M M^T would be the identity and R arbitrary.
! occ(i) = R(:,i)^T Re(dm_c) R(:,i) is the occupation of the real orbital i
! (only the real part of the density acts on real orbitals); it equals
! sig2(i) for p = 1.
! Printed per orbital: sig2, occupation, and the largest |R(:,i)^T v_j|^2 over
! the complex natural orbitals v_j with the index j (1 if the real orbital is
! a complex natural orbital up to a phase).
  END_DOC
  complex*16, intent(in)         :: dm_c(mo_num,mo_num)
  double precision, intent(in)   :: p
  double precision, intent(out)  :: R(mo_num,mo_num), sig2(mo_num), occ(mo_num)

  integer                        :: n, i, j, jbest
  double precision               :: x, best, nmin
  complex*16, allocatable        :: V(:,:)
  double precision, allocatable  :: ev(:), M(:,:), D(:), Wt(:,:), dm_re(:,:)

  n = mo_num
  if (p <= 0.d0) then
    print *, irp_here, ': the exponent p must be positive, p = ', p
    stop 1
  endif

  ! Complex natural orbitals and occupations
  allocate(ev(n), V(n,n))
  call lapack_diag_complex(ev, V, dm_c, n, n)
  nmin = minval(ev)
  if (nmin < -1.d-8) then
    write(*,'(A,ES12.4,A)') ' Warning: smallest occupation of the Hermitian density ', nmin, ', set to 0'
  endif

  ! M = [Re B, Im B], B = V diag(n^(p/2))
  allocate(M(n,2*n), D(n), Wt(2*n,2*n))
  do j=1,n
    x = max(ev(j), 0.d0)**(0.5d0*p)
    M(:,j)   = dble (V(:,j)) * x
    M(:,n+j) = dimag(V(:,j)) * x
  enddo
  call svd(M, n, R, n, D, Wt, 2*n, n, 2*n)
  do i=1,n
    sig2(i) = D(i)**2
  enddo
  deallocate(M, D, Wt)

  ! Occupations of the real orbitals and closest complex natural orbital
  allocate(dm_re(n,n))
  dm_re(:,:) = dble(dm_c(:,:))
  do i=1,n
    occ(i) = dot_product(R(:,i), matmul(dm_re, R(:,i)))
  enddo

  write(*,'(A,F8.4,A)') ' Weighted SVD of the complex natural orbitals, exponent p = ', p, &
       ' (eigenvectors of Re(gamma^p))'
  write(*,'(A)') ' ====== ================ ================ ============ ======'
  write(*,'(A)') '   MO   eigenvalue of     occupation       closest complex NO'
  write(*,'(A)') '          Re(gamma^p)     (real orbital)   |r^T v|^2     index'
  write(*,'(A)') ' ====== ================ ================ ============ ======'
  do i=1,n
    best = -1.d0
    jbest = 0
    do j=1,n
      x = cdabs(sum(R(:,i)*V(:,j)))**2
      if (x > best) then
        best = x
        jbest = n+1-j   ! zheev gives increasing occupations: index by decreasing occupation
      endif
    enddo
    write(*,'(I7,1X,F16.10,1X,F16.10,1X,F12.8,1X,I6)') i, sig2(i), occ(i), best, jbest
  enddo
  write(*,'(A)') ' ====== ================ ================ ============ ======'

  deallocate(ev, V, dm_re)

end


subroutine natorb_complex_save_rotation(R, occ, label)
  implicit none
  BEGIN_DOC
! Rotates the current MOs by the real orthogonal matrix R (columns: new
! orbitals in the current MO basis), sets their occupations occ and their label,
! then saves them and the reference determinant, as natorb_complex_save does
! for the eigenvectors of a real density matrix.
  END_DOC
  double precision, intent(in)   :: R(mo_num,mo_num), occ(mo_num)
  character*(64), intent(in)     :: label
  integer                        :: i
  double precision, allocatable  :: mo_coef_old(:,:)

  allocate(mo_coef_old(ao_num,mo_num))
  mo_coef_old = mo_coef
  call dgemm('N','N', ao_num, mo_num, mo_num, 1.d0, mo_coef_old, size(mo_coef_old,1), &
             R, size(R,1), 0.d0, mo_coef, size(mo_coef,1))
  deallocate(mo_coef_old)
  do i=1,mo_num
    mo_occ(i) = occ(i)
  enddo
  mo_label = label
  write (6,'(A)') 'MOs are now **'//trim(label)//'**'
  ! mo_coef changed: mo_overlap, used by orthonormalize_mos, must follow
  SOFT_TOUCH mo_coef mo_occ

  call nullify_small_elements(ao_num,mo_num,mo_coef,size(mo_coef,1),1.d-10)
  call orthonormalize_mos
  call save_mos
  call save_ref_determinant
end


subroutine natorb_complex_diag_check(diag_name, mode, prog)
  implicit none
  BEGIN_DOC
! Checks the method (cs_natorb_diag, cap_natorb_diag) that gives real orbitals
! from the density of mode (natorb_complex_mode): real_dm, or complex_svd with
! the Hermitian density (mode 1) only. Stops with a message otherwise.
  END_DOC
  character*(*), intent(in)      :: diag_name, prog
  integer, intent(in)            :: mode
  select case (trim(diag_name))
    case ('real_dm')
    case ('complex_svd')
      if (mode /= 1) then
        print *, trim(prog)//': complex_svd needs the hermitian density matrix'
        stop 1
      endif
    case default
      print *, trim(prog)//': unknown method ', trim(diag_name), ' (real_dm or complex_svd)'
      stop 1
  end select
end


subroutine natorb_complex_svd_save(coef, vals, vals_t, p, dm_name, label, min_occ, scan_name, scan_val, n)
  implicit none
  BEGIN_DOC
! complex_svd counterpart of natorb_complex_save: builds the Hermitian complex
! density of the complex wave function coef (get_one_e_dm_mo_complex, mode 1),
! prints the weight of Im(Psi) and the trace, gets the real orbitals from the
! weighted SVD of its eigenvectors (natorb_complex_svd_weighted, exponent p)
! and saves them with their occupations, then the reference determinant.
! scan_name and scan_val (theta or eta of the saved wave function) and n (its
! number of determinants) are only printed.
  END_DOC
  complex*16, intent(in)         :: coef(N_det,N_states)
  complex*16, intent(in)         :: vals(N_det,N_states), vals_t(N_det,N_states)
  double precision, intent(in)   :: p, min_occ, scan_val
  character*(*), intent(in)      :: dm_name, scan_name
  character*(64), intent(in)     :: label
  integer, intent(in)            :: n
  integer                        :: i, m
  double precision               :: tr, tr_im
  complex*16, allocatable        :: dm_c(:,:)
  double precision, allocatable  :: w_im(:), R(:,:), sig2(:), occ(:)

  allocate(dm_c(mo_num,mo_num), w_im(N_states))
  call get_one_e_dm_mo_complex(coef, vals, vals_t, 1, dm_c, w_im)
  tr = 0.d0
  tr_im = 0.d0
  do i=1,mo_num
    tr += dble(dm_c(i,i))
    tr_im += dimag(dm_c(i,i))
  enddo
  write(*,'(A,A,A,A,A,ES16.8,A,I10)') ' Natural orbitals from the saved complex wave function (', &
      trim(dm_name), ', complex_svd): ', trim(scan_name), ' = ', scan_val, '   N_det = ', n
  do m=1,N_states
    write(*,'(A,I3,A,F12.8)') ' State ', m, '   weight of Im(Psi) = ', w_im(m)
  enddo
  write(*,'(A,F16.10,A,ES12.4,A,I6)') ' Trace of the density matrix = ', tr, '   imaginary part = ', tr_im, &
      '   electrons = ', elec_alpha_num+elec_beta_num

  allocate(R(mo_num,mo_num), sig2(mo_num), occ(mo_num))
  call natorb_complex_svd_weighted(dm_c, p, R, sig2, occ)
  write(*,'(A,F14.10,A,F14.10)') ' Occupations of the real orbitals: max = ', maxval(occ), '   min = ', minval(occ)
  if (minval(occ) < min_occ) then
    write(*,'(A,I6,A,ES10.2)') ' Warning: ', count(occ < min_occ), &
        ' occupations lower than the minimum occupation ', min_occ
  endif
  call natorb_complex_save_rotation(R, occ, label)
  deallocate(dm_c, w_im, R, sig2, occ)
end
