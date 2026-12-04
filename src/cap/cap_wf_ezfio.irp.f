! Complex wave function saved in the cap group of the EZFIO (cap_save_wf,
! cap_read_wf, cap_restart_wf): determinants and complex coefficients together,
! independent of determinants/psi_det, which keeps the real wave function.
! The coefficients are stored as produced by the complex Davidson
! (c-normalized), real and imaginary parts in a (2,n_det,n_states) array.

subroutine save_cap_wavefunction
  use bitmasks
  implicit none
  BEGIN_DOC
! Saves psi_det and psi_cap_coef (current order, no sorting nor renormalization)
! with eta_cap, the total complex energies and mo_label in the cap group of
! the EZFIO. psi_cap_coef must be the solution of the complex Davidson on the
! current psi_det.
  END_DOC
  integer*8, allocatable         :: det_save(:,:,:)
  double precision, allocatable  :: coef_save(:,:,:), e_save(:,:)
  complex*16                     :: e
  integer                        :: i, j, k

  if (.not. mpi_master) return

  allocate(det_save(N_int,2,N_det), coef_save(2,N_det,N_states), e_save(2,N_states))
  do i = 1, N_det
    do j = 1, 2
      do k = 1, N_int
        det_save(k,j,i) = transfer(psi_det(k,j,i),1_8)
      enddo
    enddo
  enddo
  do k = 1, N_states
    do i = 1, N_det
      coef_save(1,i,k) = dble(psi_cap_coef(i,k))
      coef_save(2,i,k) = dimag(psi_cap_coef(i,k))
    enddo
  enddo
  do k = 1, N_states
    e = psi_energy_cap(k) + dcmplx(nuclear_repulsion,0d0)
    e_save(1,k) = dble(e)
    e_save(2,k) = dimag(e)
  enddo

  ! dimensions first: EZFIO checks the array sizes against them
  call ezfio_set_cap_n_det_cap_wf(N_det)
  call ezfio_set_cap_n_states_cap_wf(N_states)
  call ezfio_set_cap_psi_cap_wf_det(det_save)
  call ezfio_set_cap_psi_cap_wf_coef(coef_save)
  call ezfio_set_cap_psi_cap_wf_energy(e_save)
  call ezfio_set_cap_psi_cap_wf_eta(eta_cap)
  call ezfio_set_cap_psi_cap_wf_mo_label(mo_label)
  deallocate(det_save, coef_save, e_save)

  write(*,'(A,ES16.8,A,I10)') ' Saved CAP wave function: eta = ', eta_cap, '   N_det = ', N_det

end


subroutine cap_wf_stored(n, eta_read, ok)
  implicit none
  BEGIN_DOC
! Checks that a complex wave function saved by cap_save_wf can be read: present,
! same mo_label (not Obsolete, the label written when the MOs are changed after
! the save) and same number of states. Returns its number of determinants
! and its eta. Prints the reason when it cannot be used.
  END_DOC
  integer, intent(out)           :: n
  double precision, intent(out)  :: eta_read
  logical, intent(out)           :: ok
  logical                        :: has
  character*(64)                 :: label
  integer                        :: nst

  n = 0
  eta_read = 0.d0
  ok = .False.
  if (.not. mpi_master) return

  call ezfio_has_cap_psi_cap_wf_coef(has)
  if (.not. has) then
    print *, 'No saved CAP wave function in the EZFIO (cap_save_wf)'
    return
  endif
  call ezfio_get_cap_psi_cap_wf_mo_label(label)
  if (label == 'Obsolete') then
    print *, 'Saved CAP wave function marked obsolete (mo_label Obsolete): the MOs were changed'
    return
  endif
  if (label /= mo_label) then
    print *, 'Saved CAP wave function on other MOs: mo_label ', trim(label), ' instead of ', trim(mo_label)
    return
  endif
  call ezfio_get_cap_n_states_cap_wf(nst)
  if (nst /= N_states) then
    print *, 'Saved CAP wave function with ', nst, ' states instead of ', N_states
    return
  endif
  call ezfio_get_cap_n_det_cap_wf(n)
  call ezfio_get_cap_psi_cap_wf_eta(eta_read)
  ok = .True.

end


subroutine cap_wf_read(n, det, coef)
  use bitmasks
  implicit none
  BEGIN_DOC
! Reads the n determinants and complex coefficients saved by cap_save_wf
! (call cap_wf_stored first), in the order in which they were saved.
  END_DOC
  integer, intent(in)            :: n
  integer(bit_kind), intent(out) :: det(N_int,2,n)
  complex*16, intent(out)        :: coef(n,N_states)
  integer*8, allocatable         :: det_read(:,:,:)
  double precision, allocatable  :: coef_read(:,:,:)
  integer                        :: i, j, k

  allocate(det_read(N_int,2,n), coef_read(2,n,N_states))
  call ezfio_get_cap_psi_cap_wf_det(det_read)
  call ezfio_get_cap_psi_cap_wf_coef(coef_read)
  do i = 1, n
    do j = 1, 2
      do k = 1, N_int
        det(k,j,i) = transfer(det_read(k,j,i),1_bit_kind)
      enddo
    enddo
  enddo
  do k = 1, N_states
    do i = 1, n
      coef(i,k) = dcmplx(coef_read(1,i,k), coef_read(2,i,k))
    enddo
  enddo
  deallocate(det_read, coef_read)

end


subroutine cap_wf_read_on_psi_det(ok)
  use bitmasks
  implicit none
  BEGIN_DOC
! Maps the complex wave function saved by cap_save_wf onto the current psi_det
! (remap_complex_guess: 0 for the determinants it does not contain, Hermitian
! normalization) and puts it in psi_cap_coef, as the guess of the complex
! Davidson. ok is false (psi_cap_coef unchanged) if it cannot be used.
  END_DOC
  logical, intent(out)           :: ok
  integer                        :: n
  double precision               :: eta_read
  integer(bit_kind), allocatable :: det(:,:,:)
  complex*16, allocatable        :: coef(:,:)

  call cap_wf_stored(n, eta_read, ok)
  if (.not. ok) return

  allocate(det(N_int,2,n), coef(n,N_states))
  call cap_wf_read(n, det, coef)
  call remap_complex_guess(n, det, coef, psi_cap_coef)
  touch psi_cap_coef
  deallocate(det, coef)

  write(*,'(A,ES16.8,A,I10,A,I10)') ' Read CAP wave function: eta = ', eta_read, &
                                    '   N_det saved = ', n, '   current N_det = ', N_det
  if (dabs(eta_read - eta_cap) > 1.d-10) then
    write(*,'(A,ES16.8,A)') ' Warning: saved at another eta than eta_cap = ', eta_cap, &
                            ' (used as a guess only)'
  endif

end
