! In the cs module, so that diagonalize_h_cs can map a saved complex wave
! function (cs_wf_ezfio.irp.f); cipsi, which depends on cs, still calls it.
! Kept in its own file: the programs that only use the CAP (cap_fci) call it
! through run_stochastic_cap_cipsi, and the linker must not pull with it the
! rest of the CS code.

subroutine cs_remap_guess(n_old, det_old, coef_old, u)
  use bitmasks
  implicit none
  BEGIN_DOC
! Maps the complex coefficients of the determinants det_old onto the current
! psi_det (determinants absent from det_old get 0, e.g. those added by
! make_s2_eigenfunction) and normalizes each state with the Hermitian norm.
! Used as the guess of the complex Davidson.
  END_DOC
  integer, intent(in)            :: n_old
  integer(bit_kind), intent(in)  :: det_old(N_int,2,n_old)
  complex*16, intent(in)         :: coef_old(n_old,N_states)
  complex*16, intent(out)        :: u(N_det,N_states)

  integer, external              :: get_index_in_psi_det_sorted_bit
  integer(bit_kind), allocatable :: det_srt(:,:,:)
  double precision, allocatable  :: pos(:,:), pos_srt(:,:)
  double precision               :: norm
  integer                        :: i, k, s

  ! psi_det index of each determinant of psi_det_sorted_bit: sort the indices
  ! with the same routine as the psi_det_sorted_bit provider
  allocate(det_srt(N_int,2,N_det), pos(N_det,1), pos_srt(N_det,1))
  do i = 1, N_det
    pos(i,1) = dble(i)
  enddo
  call sort_dets_by_det_search_key(N_det, psi_det, pos, N_det, det_srt, pos_srt, 1)
  PROVIDE psi_det_sorted_bit

  u = (0.d0,0.d0)
  do i = 1, n_old
    k = get_index_in_psi_det_sorted_bit(det_old(1,1,i), N_int)
    if (k > 0) then
      u(nint(pos_srt(k,1)),:) = coef_old(i,:)
    endif
  enddo

  do s = 1, N_states
    norm = 0.d0
    do i = 1, N_det
      norm += dble(dconjg(u(i,s))*u(i,s))
    enddo
    u(:,s) = u(:,s) / dsqrt(norm)
  enddo
  deallocate(det_srt, pos, pos_srt)

end
