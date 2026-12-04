! Maps complex coefficients saved on a list of determinants onto the current
! psi_det. Used as the guess of the complex Davidson by the CS and CAP CIPSI
! loops (cipsi) and to read a saved complex wave function (cs, cap). It is in
! the cap module because cs and cipsi both depend on it; it only maps complex
! coefficients, nothing CAP-specific. Formerly cs_remap_guess in
! src/cipsi/cs_warm_start.irp.f.

subroutine remap_complex_guess(n_old, det_old, coef_old, u)
  use bitmasks
  implicit none
  BEGIN_DOC
! Maps the complex coefficients of the determinants det_old onto the current
! psi_det, and normalizes each state with the Hermitian norm. Determinants of
! psi_det absent from det_old (e.g. those added by make_s2_eigenfunction, if any) get
! a zero coefficient. Used as the guess of the complex Davidson.
!
! psi_det may have been reordered by make_s2_eigenfunction, so the
! determinants are found with get_index_in_psi_det_sorted_bit, and the
! position in psi_det of each entry of psi_det_sorted_bit is recovered by
! sorting the indices 1..N_det with the same routine as the provider of
! psi_det_sorted_bit.
  END_DOC
  integer, intent(in)            :: n_old
  integer(bit_kind), intent(in)  :: det_old(N_int,2,n_old)
  complex*16, intent(in)         :: coef_old(n_old,N_states)
  complex*16, intent(out)        :: u(N_det,N_states)

  integer, external              :: get_index_in_psi_det_sorted_bit
  integer(bit_kind), allocatable :: det_srt(:,:,:)
  double precision, allocatable  :: pos(:,:), pos_srt(:,:)
  integer, allocatable           :: iorder(:)
  double precision               :: norm
  integer                        :: i, k, s

  ! pos_srt(k,1): index in psi_det of the k-th determinant of psi_det_sorted_bit
  allocate(det_srt(N_int,2,N_det), pos(N_det,1), pos_srt(N_det,1), iorder(N_det))
  do i = 1, N_det
    pos(i,1) = dble(i)
  enddo
  call sort_dets_by_det_search_key(N_det, psi_det, pos, N_det, det_srt, pos_srt, iorder, 1)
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
  deallocate(det_srt, pos, pos_srt, iorder)

end
