program diagonalize_h_cs

  implicit none

  BEGIN_DOC
  ! Entry point for the Complex Scaling diagonalization program.
  !
  ! Calls cs(), which diagonalizes the CS Hamiltonian
  ! H_CS = e^{-i*theta} * (H + (e^{-i*theta} - 1)*T) using the Davidson algorithm,
  ! then prints the complex energies for each state and theta value.
  !
  ! With cs_read_wf, the complex wave function saved by cs_save_wf is the guess
  ! of the complex Davidson; with cs_save_wf, the solution at the base theta is
  ! saved (cs restores it after the scan).
  END_DOC

  complex*16, allocatable :: l_en(:,:)
  logical                 :: ok
  if (cs_read_wf) then
    call cs_wf_read_on_psi_det(ok)
    if (.not. ok) then
      print *, 'cs_read_wf: no usable saved CS wave function, guess from psi_coef'
    endif
  endif
  allocate(l_en(N_states, n_steps_cs))
  call cs(l_en, .true.)
  if (cs_save_wf) then
    call save_cs_wavefunction
  endif
  deallocate(l_en)

end
