program save_natorb_cap
  implicit none
  BEGIN_DOC
! Saves in the |EZFIO| real natural orbitals built from the complex wave
! function saved by cap_save_wf (cap group), instead of the real wave function
! used by save_natorb.
!
! The density matrix is chosen by cap_natorb_dm (hermitian by default:
! average of the densities of Re(Psi) and Im(Psi), see
! src/cap/natorb_complex.irp.f), and the way to get real orbitals from it by
! cap_natorb_diag: real_dm (default) diagonalizes its real part; complex_svd
! takes the left singular vectors of the complex natural orbitals weighted by
! their occupation to the power cap_natorb_svd_power/2, i.e. the eigenvectors of
! Re(gamma^p), orthonormal by construction. The orbitals get the label cap_natorb_label
! (Natural by default; qp_edit only accepts a fixed list of labels). As in
! save_natorb, the real wave function is reset to the reference determinant and
! the |MO| integrals are marked to be recomputed; the saved complex wave
! function, expressed on the previous orbitals, is marked obsolete (mo_label
! Obsolete) so that cap_wf_stored rejects it afterwards.
!
! CAP counterpart of save_natorb_cs.
  END_DOC
  PROVIDE nucl_coord
  ! The real wave function of determinants/ is not used: with read_wf false,
  ! psi_det and psi_coef start from Hartree-Fock (size 1) and are replaced by
  ! the saved complex wave function, whatever the N_det of determinants/
  read_wf = .False.
  touch read_wf
  call run_save_natorb_cap
  call ezfio_set_mo_two_e_ints_io_mo_two_e_integrals('None')
  call ezfio_set_mo_one_e_ints_io_mo_one_e_integrals('None')
  call ezfio_set_mo_one_e_ints_io_mo_integrals_kinetic('None')
  call ezfio_set_mo_one_e_ints_io_mo_integrals_n_e('None')
  call ezfio_set_mo_one_e_ints_io_mo_integrals_pseudo('None')
end


subroutine run_save_natorb_cap
  use bitmasks
  implicit none
  BEGIN_DOC
! Reads the saved complex wave function, installs its determinants as psi_det,
! builds the density matrix (cap_natorb_dm), gets real orbitals from it
! (cap_natorb_diag) and saves them, then the reference determinant, and marks
! the saved complex wave function obsolete.
  END_DOC
  integer                        :: n, mode
  double precision               :: eta_read
  logical                        :: ok
  character*(64)                 :: label, label_obs
  integer(bit_kind), allocatable :: det(:,:,:)
  complex*16, allocatable        :: coef(:,:), vals(:,:), vals_t(:,:)
  double precision, allocatable  :: dm_r(:,:), w_im(:)

  call natorb_complex_mode(cap_natorb_dm, 'save_natorb_cap', mode)
  label = cap_natorb_label
  call natorb_complex_check_label(label, 'save_natorb_cap')
  call natorb_complex_diag_check(cap_natorb_diag, mode, 'save_natorb_cap')

  call cap_wf_stored(n, eta_read, ok)
  if (.not. ok) then
    print *, 'save_natorb_cap: no usable saved complex wave function (cap_save_wf)'
    stop 1
  endif
  allocate(det(N_int,2,n), coef(n,N_states))
  call cap_wf_read(n, det, coef)
  call natorb_complex_set_wf(n, det, coef)

  allocate(vals(N_det,N_states), vals_t(N_det,N_states))
  call get_psi_bilinear_matrix_values_cap(coef, vals)
  call get_psi_bilinear_matrix_transp_values_cap(coef, vals_t)
  if (trim(cap_natorb_diag) == 'real_dm') then
    allocate(dm_r(mo_num,mo_num), w_im(N_states))
    call get_one_e_dm_mo_real_complex(coef, vals, vals_t, mode, dm_r, w_im)
    call natorb_complex_save(dm_r, w_im, cap_natorb_dm, label, cap_natorb_min_occ, 'eta', eta_read, n)
    deallocate(dm_r, w_im)
  else
    call natorb_complex_svd_save(coef, vals, vals_t, cap_natorb_svd_power, cap_natorb_dm, label, &
        cap_natorb_min_occ, 'eta', eta_read, n)
  endif
  deallocate(vals, vals_t)

  ! The saved complex wave function is expressed on the previous MOs, which
  ! may have the same label: mark it obsolete so that cap_wf_stored rejects it
  label_obs = 'Obsolete'
  call ezfio_set_cap_psi_cap_wf_mo_label(label_obs)
  print *, 'Saved CAP wave function marked obsolete (expressed on the previous MOs)'

  deallocate(det, coef)

end
