! Real natural orbitals from the complex wave function saved by cs_save_wf
! (program save_natorb_cs). With C = a + i b, the Hermitian density is
! D(a,a) + D(b,b) + i [D(a,b) - D(b,a)]; for real orbitals only its real
! part matters (the imaginary part is antisymmetric), and it is the average of
! the densities of Re(Psi) and Im(Psi): positive, trace N, independent of the
! phase of Psi (cs_natorb_dm hermitian). The c-product density
! D(a,a) - D(b,b) (c_product) and the density of Re(Psi) (real_part) are kept
! for comparison.

subroutine get_one_e_dm_mo_real_cs(psi_coef_cs, mode, dm_r, w_im)
  use bitmasks
  implicit none
  BEGIN_DOC
! Spin-summed real one-body density matrix in the MO basis of the complex
! wave function psi_coef_cs (on the current psi_det), normalized and averaged
! over the states with state_average_weight:
!   mode 1 (hermitian) : sum_ij Re(C_i^* C_j) <i|a^+_p a_q|j> / sum_i |C_i|^2
!   mode 2 (c_product) : sum_ij Re(C_i C_j)   <i|a^+_p a_q|j> / Re(sum_i C_i^2)
!   mode 3 (real_part) : sum_ij a_i a_j       <i|a^+_p a_q|j> / sum_i a_i^2
! w_im(k) : weight of the imaginary part of state k, sum b^2 / sum |C|^2.
  END_DOC
  complex*16, intent(in)         :: psi_coef_cs(N_det,N_states)
  integer, intent(in)            :: mode
  double precision, intent(out)  :: dm_r(mo_num,mo_num)
  double precision, intent(out)  :: w_im(N_states)

  integer                        :: j,l,m,k_a,k_b
  integer                        :: occ(N_int*bit_kind_size,2)
  complex*16                     :: ck, cl
  double precision               :: f, phase, nrm
  integer                        :: h1,h2,p1,p2, degree
  integer(bit_kind)              :: tmp_det(N_int,2), tmp_det2(N_int)
  integer                        :: exc(0:2,2),n_occ(2)
  integer                        :: krow, kcol, lrow, lcol
  double precision, allocatable  :: dm_st(:,:,:), tmp(:,:,:)
  complex*16, allocatable        :: vals(:,:), vals_t(:,:)

  PROVIDE psi_det psi_bilinear_matrix_rows psi_bilinear_matrix_transp_rows

  allocate(vals(N_det,N_states), vals_t(N_det,N_states), dm_st(mo_num,mo_num,N_states))
  call get_psi_bilinear_matrix_values_cs(psi_coef_cs, vals)
  call get_psi_bilinear_matrix_transp_values_cs(psi_coef_cs, vals_t)

  dm_st = 0.d0
  !$OMP PARALLEL DEFAULT(NONE)                                        &
      !$OMP PRIVATE(j,k_a,k_b,l,m,occ,ck,cl,f,phase,h1,h2,p1,p2,degree,exc, &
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
      call cs_natorb_weight(mode, ck, ck, f)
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
          call cs_natorb_weight(mode, vals(k_a,m), vals(l,m), f)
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
      call cs_natorb_weight(mode, ck, ck, f)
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
          call cs_natorb_weight(mode, vals_t(k_b,m), vals_t(l,m), f)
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
        nrm = sum(cdabs(psi_coef_cs(1:N_det,m))**2)
      case (2)
        nrm = dble(sum(psi_coef_cs(1:N_det,m)**2))
      case default
        nrm = sum(dble(psi_coef_cs(1:N_det,m))**2)
    end select
    w_im(m) = sum(dimag(psi_coef_cs(1:N_det,m))**2) / sum(cdabs(psi_coef_cs(1:N_det,m))**2)
    dm_r(:,:) = dm_r(:,:) + dm_st(:,:,m) * (state_average_weight(m) / nrm)
  enddo
  deallocate(vals, vals_t, dm_st)

end


subroutine cs_natorb_weight(mode, ci, cj, f)
  implicit none
  BEGIN_DOC
! Weight of the pair of coefficients (C_i, C_j) in the real density matrix of
! get_one_e_dm_mo_real_cs: Re(C_i^* C_j), Re(C_i C_j) or Re(C_i) Re(C_j).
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
