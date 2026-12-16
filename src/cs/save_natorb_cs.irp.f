program save_natorb_cs
  implicit none
  BEGIN_DOC
! Saves in the |EZFIO| real natural orbitals built from the complex wave
! function saved by cs_save_wf (cs group), instead of the real wave function
! used by save_natorb.
!
! The density matrix is chosen by cs_natorb_dm (hermitian by default:
! average of the densities of Re(Psi) and Im(Psi), see natorb_cs.irp.f), and
! the way the real orbitals are obtained from it by cs_natorb_diag (real_dm by
! default: diagonalization of its real part; complex_re and complex_abs:
! diagonalization of the complex density, then real part or signed modulus of
! the eigenvectors; complex_svd: same diagonalization, then real orbitals built
! one group after the other by SVD of [Re V, Im V] projected out of the
! previous ones; see cs_natorb_from_complex_dm). The
! orbitals get the label cs_natorb_label (Natural by default; qp_edit only
! accepts a fixed list of labels). As in save_natorb, the real wave function
! is reset to the reference determinant and the |MO| integrals are marked to
! be recomputed; the saved complex wave function, expressed on the previous
! orbitals, is marked obsolete so that cs_wf_stored rejects it afterwards,
! unless cs_natorb_project_wf is true: it is then projected onto the new
! orbitals and saved with their label (cs_wf_project_rotation), so that the
! next CS-CIPSI can restart from it (cs_restart_wf).
  END_DOC
  PROVIDE nucl_coord
  ! The real wave function of determinants/ is not used: with read_wf false,
  ! psi_det and psi_coef start from Hartree-Fock (size 1) and are replaced by
  ! the saved complex wave function, whatever the N_det of determinants/
  read_wf = .False.
  touch read_wf
  call run_save_natorb_cs
  call ezfio_set_mo_two_e_ints_io_mo_two_e_integrals('None')
  call ezfio_set_mo_one_e_ints_io_mo_one_e_integrals('None')
  call ezfio_set_mo_one_e_ints_io_mo_integrals_kinetic('None')
  call ezfio_set_mo_one_e_ints_io_mo_integrals_n_e('None')
  call ezfio_set_mo_one_e_ints_io_mo_integrals_pseudo('None')
end


subroutine run_save_natorb_cs
  use bitmasks
  implicit none
  BEGIN_DOC
! Reads the saved complex wave function, installs its determinants as psi_det,
! builds the density matrix (cs_natorb_dm), diagonalizes it (cs_natorb_diag)
! and saves the natural orbitals, then the reference determinant.
  END_DOC
  integer                        :: n, i, m, mode, dmode, n_neg
  double precision               :: theta_read, tr, tr_im
  logical                        :: ok
  character*(64)                 :: label, label_obs
  integer(bit_kind), allocatable :: det(:,:,:)
  complex*16, allocatable        :: coef(:,:)
  double precision, allocatable  :: dm_r(:,:), w_im(:), eigval(:), eigvec(:,:)
  double precision, allocatable  :: occ_im(:), R(:,:), mo_coef_new(:,:), mo_coef_old(:,:)
  complex*16, allocatable        :: dm_c(:,:)

  select case (trim(cs_natorb_dm))
    case ('hermitian')
      mode = 1
    case ('c_product')
      mode = 2
    case ('real_part')
      mode = 3
    case default
      print *, 'save_natorb_cs: unknown cs_natorb_dm ', trim(cs_natorb_dm), &
               ' (hermitian, c_product or real_part)'
      stop 1
  end select

  select case (trim(cs_natorb_diag))
    case ('real_dm')
      dmode = 0
    case ('complex_re')
      dmode = 1
    case ('complex_abs')
      dmode = 2
    case ('complex_svd')
      dmode = 3
    case default
      print *, 'save_natorb_cs: unknown cs_natorb_diag ', trim(cs_natorb_diag), &
               ' (real_dm, complex_re, complex_abs or complex_svd)'
      stop 1
  end select
  if (dmode /= 0 .and. mode == 3) then
    print *, 'save_natorb_cs: cs_natorb_diag ', trim(cs_natorb_diag), &
             ' needs cs_natorb_dm hermitian or c_product'
    stop 1
  endif

  label = cs_natorb_label
  select case (trim(label))
    case ('Guess','Orthonormalized','Canonical','Natural','Localized','MCSCF','None')
    case default
      print *, 'save_natorb_cs: cs_natorb_label must be one of Guess, Orthonormalized, ', &
               'Canonical, Natural, Localized, MCSCF, None (MO labels accepted by qp_edit)'
      stop 1
  end select

  call cs_wf_stored(n, theta_read, ok)
  if (.not. ok) then
    print *, 'save_natorb_cs: no usable saved complex wave function (cs_save_wf)'
    stop 1
  endif
  allocate(det(N_int,2,n), coef(n,N_states))
  call cs_wf_read(n, det, coef)
  ! MOs of the saved wave function, for its projection onto the new ones
  if (cs_natorb_project_wf) then
    allocate(mo_coef_old(ao_num,mo_num))
    mo_coef_old = mo_coef
  endif

  ! The saved determinants become the current wave function (psi_coef only
  ! fixes the array sizes of the bilinear providers; the density uses coef)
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

  allocate(dm_r(mo_num,mo_num), w_im(N_states))
  if (dmode == 0) then
    call get_one_e_dm_mo_real_cs(coef, mode, dm_r, w_im)
  else
    allocate(dm_c(mo_num,mo_num))
    call get_one_e_dm_mo_complex_cs(coef, mode, dm_c, w_im)
  endif

  tr = 0.d0
  tr_im = 0.d0
  do i=1,mo_num
    if (dmode == 0) then
      tr += dm_r(i,i)
    else
      tr += dble(dm_c(i,i))
      tr_im += dimag(dm_c(i,i))
    endif
  enddo
  write(*,'(A,A,A,A,A,ES16.8,A,I10)') ' Natural orbitals from the saved CS wave function (', trim(cs_natorb_dm), &
                                  ', ', trim(cs_natorb_diag), '): theta = ', theta_read, '   N_det = ', n
  do m=1,N_states
    write(*,'(A,I3,A,F12.8)') ' State ', m, '   weight of Im(Psi) = ', w_im(m)
  enddo
  write(*,'(A,F16.10,A,I6)') ' Trace of the density matrix = ', tr, '   electrons = ', elec_alpha_num+elec_beta_num
  if (dmode /= 0) then
    write(*,'(A,ES12.4)') ' Imaginary part of the trace = ', tr_im
  endif

  allocate(eigval(mo_num))
  if (dmode == 0) then
    ! True eigenvalues (the SVD below only gives their absolute values): they
    ! are the occupation numbers, negative only for a non-positive density
    allocate(eigvec(mo_num,mo_num))
    call lapack_diag(eigval, eigvec, dm_r, mo_num, mo_num)
    deallocate(eigvec)
  else
    ! Eigenvectors of the complex density, made real (Re, signed modulus or
    ! sequential SVD), orthonormal; eigval = real parts of the occupations
    allocate(occ_im(mo_num), R(mo_num,mo_num))
    call cs_natorb_from_complex_dm(dm_c, mode, dmode, cs_natorb_degen_tol, eigval, occ_im, R)
    write(*,'(A,ES12.4)') ' Largest |Im occupation| = ', maxval(dabs(occ_im))
  endif
  n_neg = 0
  do i=1,mo_num
    if (eigval(i) < cs_natorb_min_occ) n_neg += 1
  enddo
  write(*,'(A,F14.10,A,F14.10)') ' Occupations: max = ', maxval(eigval), '   min = ', minval(eigval)
  if (n_neg > 0) then
    write(*,'(A,I6,A,ES10.2)') ' Warning: ', n_neg, ' occupations lower than cs_natorb_min_occ = ', cs_natorb_min_occ
  endif

  if (dmode == 0) then
    call mo_as_svd_vectors_of_mo_matrix_eig(dm_r, size(dm_r,1), mo_num, mo_num, mo_occ, label)
  else
    allocate(mo_coef_new(ao_num,mo_num))
    mo_coef_new = mo_coef
    call dgemm('N','N', ao_num, mo_num, mo_num, 1.d0, mo_coef_new, size(mo_coef_new,1), &
               R, size(R,1), 0.d0, mo_coef, size(mo_coef,1))
    do i=1,mo_num
      mo_occ(i) = eigval(i)
    enddo
    mo_label = label
    write (6,'(A)') 'MOs are now **'//trim(label)//'**'
    deallocate(mo_coef_new, occ_im, R, dm_c)
    SOFT_TOUCH mo_coef
  endif
  deallocate(eigval)
  soft_touch mo_occ

  call nullify_small_elements(ao_num,mo_num,mo_coef,size(mo_coef,1),1.d-10)
  call orthonormalize_mos
  call save_mos
  call save_ref_determinant
  if (cs_natorb_project_wf) then
    ! Saved complex wave function rewritten on the new MOs, with their label
    call cs_wf_project_rotation(n, det, coef, mo_coef_old, cs_natorb_project_min_weight)
    deallocate(mo_coef_old)
  else
    ! The saved complex wave function is expressed on the previous MOs, which
    ! may have the same label: mark it obsolete so that cs_wf_stored rejects it
    label_obs = 'Obsolete'
    call ezfio_set_cs_psi_cs_wf_mo_label(label_obs)
    print *, 'Saved CS wave function marked obsolete (expressed on the previous MOs)'
  endif

  deallocate(det, coef, dm_r, w_im)

end
