program diagonalize_h_cap

  implicit none
  BEGIN_DOC
  ! Entry point for the CAP diagonalization program.
  !
  ! Calls cap(), which diagonalizes the CAP Hamiltonian with the Davidson algorithm on
  ! the eta grid and prints the complex energies.
  !
  ! With cap_read_wf, the complex wave function saved by cap_save_wf is the
  ! guess of the complex Davidson; with cap_save_wf, the solution at the base
  ! eta is saved (cap_scan restores it after the scan).
  END_DOC

  logical                 :: ok
  if (cap_read_wf) then
    call cap_wf_read_on_psi_det(ok)
    if (.not. ok) then
      print *, 'cap_read_wf: no usable saved CAP wave function, guess from psi_coef'
    endif
  endif
  call cap()
  if (cap_save_wf) then
    call save_cap_wavefunction
  endif

end
