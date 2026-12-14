subroutine run_stochastic_cap_cipsi(Ev,PT2) 
  use selection_types
  implicit none
  BEGIN_DOC
! Selected Full Configuration Interaction with Stochastic selection and PT2.
! Uses a Complex Absorbing Potential (CAP): determinants are selected at the
! base eta and the other eta values are re-diagonalized on the same space.
  END_DOC
  integer                        :: i,j,k,l
  double precision, intent(out)  :: Ev(N_states), PT2(N_states) 
  double precision, allocatable  :: zeros(:)
  integer                        :: to_select
  type(pt2_type)                 :: pt2_data, pt2_data_err
  logical, external              :: qp_stop
  double precision, external     :: pt2_stop_value
  logical, external              :: cap_cipsi_continue


  double precision :: rss
  double precision, external :: memory_of_double
  complex*16, allocatable :: tmp_cap(:,:)
  integer(bit_kind), allocatable :: tmp_det(:,:,:)

  ! Trajectory collection (shared output with run_stochastic_cap_cipsi_per_eta)
  ! (cap_rec instead of cap: a local named cap would shadow the subroutine cap())
  integer                        :: s, nrec, cap_rec, cipsi_iter, it, n_eta
  double precision               :: eta0, deta, eta_val
  double precision, allocatable  :: rec(:,:), rec_tmp(:,:)
  complex*16, allocatable        :: l_energy_scan(:,:), e_eta(:,:)

  PROVIDE H_apply_buffer_allocated distributed_davidson mo_two_e_integrals_in_map

  threshold_generators = 1.d0
  SOFT_TOUCH threshold_generators

  rss = memory_of_double(N_states)*4.d0
  call check_mem(rss,irp_here)

  nrec = 0 ; cap_rec = 0 ; cipsi_iter = 0
  n_eta = n_steps_cap ; eta0 = eta_cap ; deta = eta_step_size
  allocate(l_energy_scan(N_states,n_steps_cap), e_eta(N_states,n_steps_cap))
  e_eta = (0d0,0d0)

  allocate (zeros(N_states))
  call pt2_alloc(pt2_data, N_states)
  call pt2_alloc(pt2_data_err, N_states)

  double precision               :: hf_energy_ref
  logical                        :: has
  double precision               :: relative_error

  relative_error=PT2_relative_error

  zeros = 0.d0
  pt2_data % pt2   = -huge(1.e0)
  pt2_data % pt2_im = -huge(1.e0)
  pt2_data % rpt2  = -huge(1.e0)
  pt2_data % overlap= 0.d0
  pt2_data % variance = huge(1.e0)

  if (s2_eig) then
    call make_s2_eigenfunction
  endif
  call diagonalize_CI
  call save_wavefunction
  if (do_cap) then
    do k = 1, N_states
        do i = 1, N_det
            psi_cap_coef(i,k) = dcmplx(psi_coef(i,k),0d0)
        enddo
    enddo
    touch psi_cap_coef
    call cap_scan(l_energy_scan, .false.)
    if (cap_save_wf) then
      call save_cap_wavefunction     ! base eta (restored by cap_scan)
    endif
    allocate(tmp_cap(N_det,N_states), tmp_det(N_int,2,N_det))
    tmp_cap = psi_cap_coef
    tmp_det = psi_det
  endif

  call ezfio_has_hartree_fock_energy(has)
  if (has) then
    call ezfio_get_hartree_fock_energy(hf_energy_ref)
  else
    hf_energy_ref = ref_bitmask_energy
  endif

  if (N_det > N_det_max) then
    psi_det = psi_det_sorted
    psi_coef = psi_coef_sorted
    N_det = N_det_max
    soft_touch N_det psi_det psi_coef
    if (s2_eig) then
      call make_s2_eigenfunction
    endif
    call diagonalize_CI
    call save_wavefunction

    if (do_cap) then
      ! psi_det is now sorted, truncated and possibly completed by
      ! make_s2_eigenfunction, while tmp_cap follows the previous order of
      ! tmp_det: map the coefficients by determinant (0 for the new ones).
      ! remap_complex_guess only maps complex coefficients, nothing CS-specific.
      call remap_complex_guess(size(tmp_cap,1), tmp_det, tmp_cap, psi_cap_coef)
      touch psi_cap_coef

      call cap_scan(l_energy_scan, .false.)
      if (cap_save_wf) then
        call save_cap_wavefunction     ! base eta (restored by cap_scan)
      endif

      deallocate(tmp_cap,tmp_det)
      allocate(tmp_cap(N_det,N_states), tmp_det(N_int,2,N_det))

      tmp_cap = psi_cap_coef
      tmp_det = psi_det
    endif

  endif

  double precision :: correlation_energy_ratio

  correlation_energy_ratio = 0.d0

  do while (                                                         &
        (N_det < N_det_max) .and.                                    &
        cap_cipsi_continue(pt2_data) .and.                                       &
        (correlation_energy_ratio <= correlation_energy_ratio_max)   &
        )
      write(*,'(A)')  '--------------------------------------------------------------------------------'
    
    to_select = int(sqrt(dble(N_states))*dble(N_det)*selection_factor)
    to_select = max(N_states_diag, to_select)

    Ev(1:N_states) = psi_energy_with_nucl_rep(1:N_states)

    if (do_cap .and. cap_pt2) then
        call build_psi_coef_cap_sorted(psi_cap_coef)
    endif
    call pt2_dealloc(pt2_data)
    call pt2_dealloc(pt2_data_err)
    call pt2_alloc(pt2_data, N_states)
    call pt2_alloc(pt2_data_err, N_states)
    call ZMQ_pt2(psi_energy_with_nucl_rep,pt2_data,pt2_data_err,relative_error,to_select) ! Stochastic PT2 and selection

    PT2(1:N_states) = pt2_data % pt2(1:N_states)
    correlation_energy_ratio = (psi_energy_with_nucl_rep(1) - hf_energy_ref)  /     &
                    (psi_energy_with_nucl_rep(1) + pt2_data % rpt2(1) - hf_energy_ref)
    correlation_energy_ratio = min(1.d0,correlation_energy_ratio)

    call write_double(6,correlation_energy_ratio, 'Correlation ratio')

    if (do_cap .and. cap_pt2) then
      call print_summary_cap(psi_energy_with_nucl_rep, &
       pt2_data, pt2_data_err, N_det,N_configuration,N_states,psi_s2)
    else
      call print_summary(psi_energy_with_nucl_rep, &
       pt2_data, pt2_data_err, N_det,N_configuration,N_states,psi_s2)
    endif

    call save_energy(psi_energy_with_nucl_rep, pt2_data % pt2)

    call increment_n_iter(psi_energy_with_nucl_rep, pt2_data)
    if (.not. cap_pt2) then
        call print_extrapolated_energy()
    endif
    call print_mol_properties()
    call write_cipsi_json(pt2_data,pt2_data_err)

    ! --- collect trajectory records: all eta (E from scan), PT2 at base eta (index 1) ---
    cipsi_iter = cipsi_iter + 1
    if (nrec + N_states*n_eta > cap_rec) then
      cap_rec = max(2*cap_rec, nrec + N_states*n_eta, 1024)
      allocate(rec_tmp(11,cap_rec))
      if (nrec > 0) rec_tmp(:,1:nrec) = rec(:,1:nrec)
      call move_alloc(rec_tmp, rec)
    endif
    do it = 1, n_eta
      eta_val = eta0 + dble(it-1)*deta
      do s = 1, N_states
        nrec = nrec + 1
        rec(1,nrec) = dble(cipsi_iter) ; rec(2,nrec) = dble(N_det)
        rec(3,nrec) = eta_val          ; rec(4,nrec) = dble(s)
        rec(5,nrec) = dble(l_energy_scan(s,it))
        rec(6,nrec) = dimag(l_energy_scan(s,it))
        if (it == 1) then
          rec(7,nrec)  = dble(l_energy_scan(s,it))  + pt2_data % pt2(s)
          rec(8,nrec)  = dimag(l_energy_scan(s,it)) + pt2_data % pt2_im(s)
          rec(9,nrec)  = pt2_data % pt2(s)
          rec(10,nrec) = pt2_data % pt2_im(s)
          rec(11,nrec) = pt2_data % variance(s)
        else
          rec(7,nrec)  = dble(l_energy_scan(s,it))
          rec(8,nrec)  = dimag(l_energy_scan(s,it))
          rec(9,nrec)  = 0d0 ; rec(10,nrec) = 0d0 ; rec(11,nrec) = 0d0
        endif
      enddo
    enddo

    if (do_cap) then
        psi_coef = psi_coef_tmpsave
        touch psi_coef
    endif

    ! Stopping test on the PT2 of the space just diagonalized, BEFORE the
    ! selection (cap_stop_before_selection): once this space has converged,
    ! enlarging it (about 2 N_det) and diagonalizing it once more is useless.
    ! The converged space is the current one, whose PT2 is known and already
    ! recorded above. The N_det_max test stays at the loop head.
    if (cap_stop_before_selection) then
      if (.not. ( cap_cipsi_continue(pt2_data) .and.                                   &
          (correlation_energy_ratio <= correlation_energy_ratio_max) )) then
        write(*,'(A,I10)') ' Stopping test passed before the selection: converged space N_det = ', N_det
        ! ZMQ_pt2 has put the selected determinants in the H_apply buffer:
        ! empty it, otherwise they would be added to the next space
        do j = 0, nproc-1
          H_apply_buffer(j)%N_det = 0
        enddo
        exit
      endif
    endif

    if (qp_stop()) exit

    ! Add selected determinants
    call copy_H_apply_buffer_to_wf()
    if (save_wf_after_selection) then
      call save_wavefunction
    endif

    PROVIDE  psi_coef
    PROVIDE  psi_det
    PROVIDE  psi_det_sorted

    call diagonalize_CI
    call save_wavefunction
    call save_energy(psi_energy_with_nucl_rep, zeros)
    if (do_cap) then
      integer(bit_kind), allocatable :: l_det(:,:,:), l_prev_det(:,:,:)
      integer, allocatable :: key(:), prev_key(:)
      integer :: idx
      logical :: ok

      allocate(l_det(N_int,2,N_det),key(N_det))
      allocate(prev_key(size(tmp_cap,1)))

      ! To match the new order of psi_det...
      l_det = psi_det
      do i = 1, N_det
        key(i) = i
      enddo
      idx = 1
      call recursive_int_sort(l_det,key,N_det,N_int,idx)

      do i = 1, size(tmp_cap,1)
        prev_key(i) = i
      enddo
      idx = 1
      call recursive_int_sort(tmp_det,prev_key,size(tmp_cap,1),N_int,idx)

      psi_cap_coef = (0d0,0d0)
      idx = 1
      do i = 1, size(tmp_cap,1)
        do l = idx, N_det

          ok = .True.
          do j = 1, 2
            do k = 1, N_int
              if (l_det(k,j,l) /= tmp_det(k,j,i)) then
                ok = .False.
                exit
              endif
            enddo
          enddo

          if (ok) then
            psi_cap_coef(key(l),:) = tmp_cap(prev_key(i),:)
            idx = l+1
            exit
          endif

        enddo
      enddo

      deallocate(key,prev_key,l_det)

      touch psi_cap_coef
      call cap_scan(l_energy_scan, .false.)
      if (cap_save_wf) then
        call save_cap_wavefunction     ! base eta (restored by cap_scan)
      endif

      deallocate(tmp_cap,tmp_det)
      allocate(tmp_cap(N_det,N_states), tmp_det(N_int,2,N_det))

      tmp_cap = psi_cap_coef
      tmp_det = psi_det
    endif
    if (qp_stop()) exit
  enddo

  ! Converged eta-scan of the final determinant set (for block B)
  e_eta(1:N_states,1:n_eta) = l_energy_scan(1:N_states,1:n_eta)

  ! If stopped because N_det > N_det_max, do an extra iteration to compute the PT2
  if ((.not.qp_stop()).and.                                          &
        (N_det > N_det_max) .and.                                    &
        cap_cipsi_continue(pt2_data) .and.                                       &
        (correlation_energy_ratio <= correlation_energy_ratio_max)   &
        ) then
    call pt2_dealloc(pt2_data)
    call pt2_dealloc(pt2_data_err)
    call pt2_alloc(pt2_data, N_states)
    call pt2_alloc(pt2_data_err, N_states)
    if (do_cap .and. cap_pt2) then
        call build_psi_coef_cap_sorted(psi_cap_coef)
    endif
    if (do_cap .and. cap_pt2) then
      deallocate(tmp_cap)
    endif
    if (do_cap .and.  cap_pt2) then
      call ZMQ_pt2(psi_energy_with_nucl_rep, pt2_data, pt2_data_err, relative_error, 0) ! Stochastic PT2
    endif

    ! --- collect converged point: all eta (E from final scan), PT2 at base eta ---
    cipsi_iter = cipsi_iter + 1
    if (nrec + N_states*n_eta > cap_rec) then
      cap_rec = max(2*cap_rec, nrec + N_states*n_eta, 1024)
      allocate(rec_tmp(11,cap_rec))
      if (nrec > 0) rec_tmp(:,1:nrec) = rec(:,1:nrec)
      call move_alloc(rec_tmp, rec)
    endif
    do it = 1, n_eta
      eta_val = eta0 + dble(it-1)*deta
      do s = 1, N_states
        nrec = nrec + 1
        rec(1,nrec) = dble(cipsi_iter) ; rec(2,nrec) = dble(N_det)
        rec(3,nrec) = eta_val          ; rec(4,nrec) = dble(s)
        rec(5,nrec) = dble(l_energy_scan(s,it))
        rec(6,nrec) = dimag(l_energy_scan(s,it))
        if (it == 1) then
          rec(7,nrec)  = dble(l_energy_scan(s,it))  + pt2_data % pt2(s)
          rec(8,nrec)  = dimag(l_energy_scan(s,it)) + pt2_data % pt2_im(s)
          rec(9,nrec)  = pt2_data % pt2(s)
          rec(10,nrec) = pt2_data % pt2_im(s)
          rec(11,nrec) = pt2_data % variance(s)
        else
          rec(7,nrec)  = dble(l_energy_scan(s,it))
          rec(8,nrec)  = dimag(l_energy_scan(s,it))
          rec(9,nrec)  = 0d0 ; rec(10,nrec) = 0d0 ; rec(11,nrec) = 0d0
        endif
      enddo
    enddo

    call save_energy(psi_energy_with_nucl_rep, pt2_data % pt2)
    if (do_cap .and. cap_pt2) then
      call print_summary_cap(psi_energy_with_nucl_rep, &
       pt2_data , pt2_data_err, N_det, N_configuration, N_states, psi_s2)
    else
      call print_summary(psi_energy_with_nucl_rep, &
       pt2_data , pt2_data_err, N_det, N_configuration, N_states, psi_s2)
    endif
    call increment_n_iter(psi_energy_with_nucl_rep, pt2_data)
    call print_extrapolated_energy()
    call print_mol_properties()
    call write_cipsi_json(pt2_data,pt2_data_err)
  endif

  ! Unified trajectory output (same shared routine as the per-eta driver)
  if (.not. allocated(rec)) allocate(rec(11,1))
  call cap_print_traj('fixed_ndet', n_eta, eta0, deta, N_states, N_det_max, pt2_max, nrec, rec, e_eta)

  call pt2_dealloc(pt2_data)
  call pt2_dealloc(pt2_data_err)
  if (allocated(rec)) deallocate(rec)
  if (allocated(l_energy_scan)) deallocate(l_energy_scan)
  if (allocated(e_eta)) deallocate(e_eta)

end
