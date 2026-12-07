subroutine cs_dav_recycle_vec(action, nvec, u)
  use bitmasks
  implicit none
  BEGIN_DOC
  ! Extra vectors of the block of the complex Davidson kept from one call of
  ! diagonalize_ci_cs to the next one (cs_dav_recycle, with cs_dav_2).
  !
  ! u : N_states vectors of the states, then nvec - N_states extra vectors, on
  !     the current psi_det
  !
  ! action = 'store' : keeps the extra vectors u(:,N_states+1:nvec) with their
  !                    determinants, in memory (single precision: they are only
  !                    used as a guess).
  ! action = 'load'  : maps the vectors kept by the last 'store' onto the current
  !                    psi_det, which may be larger (next CIPSI iteration),
  !                    smaller (truncation at the next theta) or the same (scan
  !                    of theta in a fixed space), and writes them in
  !                    u(:,N_states+1:nvec). The states are not modified.
  !                    A vector is dropped if less than w_min of its weight is
  !                    left in the current space, or if it is almost a linear
  !                    combination of the states and of the previous vectors.
  !                    The columns left are set to 0: the Davidson fills them
  !                    with random vectors. The vectors kept are freed.
  END_DOC
  character*(*), intent(in)      :: action
  integer, intent(in)            :: nvec
  complex*16, intent(inout)      :: u(N_det,nvec)

  integer, save                  :: n_old = 0, nv_old = 0
  integer(bit_kind), allocatable, save :: det_old(:,:,:)
  complex*8, allocatable, save   :: vec_old(:,:)

  ! Smallest weight left after the mapping, and smallest norm left after the
  ! orthogonalization of a normalized vector
  double precision, parameter    :: w_min = 1.d-1, o_min = 1.d-1

  integer, external              :: get_index_in_psi_det_sorted_bit
  integer(bit_kind), allocatable :: det_srt(:,:,:)
  double precision, allocatable  :: pos(:,:), pos_srt(:,:)
  complex*16, allocatable        :: q(:,:)
  integer, allocatable           :: new_of(:)
  double precision               :: norm
  complex*16                     :: zz
  logical                        :: same
  integer                        :: i, j, k, kk, ipass, n_load, n_weight, n_dep

  if (action == 'store') then
    if (allocated(det_old)) deallocate(det_old)
    if (allocated(vec_old)) deallocate(vec_old)
    n_old  = 0
    nv_old = 0
    if (nvec <= N_states) return
    n_old  = N_det
    nv_old = nvec - N_states
    allocate(det_old(N_int,2,n_old), vec_old(n_old,nv_old))
    det_old(1:N_int,1:2,1:n_old) = psi_det(1:N_int,1:2,1:n_old)
    do k = 1, nv_old
      do i = 1, n_old
        vec_old(i,k) = cmplx(real(dble(u(i,N_states+k))), real(dimag(u(i,N_states+k))))
      enddo
    enddo
    return
  endif

  ! Load
  ! ----
  do k = N_states+1, nvec
    u(1:N_det,k) = (0.d0,0.d0)
  enddo
  if ((nv_old == 0) .or. (nvec <= N_states)) return

  ! Position in psi_det of each determinant kept (0 if absent)
  allocate(new_of(n_old))
  same = (n_old == N_det)
  if (same) then
    do i = 1, N_det
      do j = 1, 2
        do k = 1, N_int
          if (det_old(k,j,i) /= psi_det(k,j,i)) same = .False.
        enddo
      enddo
      if (.not. same) exit
    enddo
  endif
  if (same) then
    do i = 1, n_old
      new_of(i) = i
    enddo
  else
    ! Same mapping as cs_remap_guess
    allocate(det_srt(N_int,2,N_det), pos(N_det,1), pos_srt(N_det,1))
    do i = 1, N_det
      pos(i,1) = dble(i)
    enddo
    call sort_dets_by_det_search_key(N_det, psi_det, pos, N_det, det_srt, pos_srt, 1)
    PROVIDE psi_det_sorted_bit
    do i = 1, n_old
      new_of(i) = 0
      k = get_index_in_psi_det_sorted_bit(det_old(1,1,i), N_int)
      if (k > 0) new_of(i) = nint(pos_srt(k,1))
    enddo
    deallocate(det_srt, pos, pos_srt)
  endif

  ! Orthonormal basis of the states
  allocate(q(N_det,N_states))
  q(1:N_det,1:N_states) = u(1:N_det,1:N_states)
  call ortho_qr_complex(q, size(q,1), N_det, N_states)

  n_load   = 0
  n_weight = 0
  n_dep    = 0
  do kk = 1, nv_old
    if (N_states + n_load == nvec) exit
    k = N_states + n_load + 1

    u(1:N_det,k) = (0.d0,0.d0)
    do i = 1, n_old
      if (new_of(i) > 0) u(new_of(i),k) = dcmplx(dble(real(vec_old(i,kk))), dble(aimag(vec_old(i,kk))))
    enddo
    norm = sum(dble(u(1:N_det,k))**2 + dimag(u(1:N_det,k))**2)

    ! The vectors kept have a Hermitian norm of 1: norm is the weight left
    if (norm < w_min) then
      n_weight += 1
      u(1:N_det,k) = (0.d0,0.d0)
      cycle
    endif
    u(1:N_det,k) = u(1:N_det,k) / dsqrt(norm)

    ! Orthogonalization to the states and to the previous vectors
    do ipass = 1, 2
      do j = 1, N_states
        zz = sum(dconjg(q(1:N_det,j)) * u(1:N_det,k))
        u(1:N_det,k) = u(1:N_det,k) - zz * q(1:N_det,j)
      enddo
      do j = N_states+1, k-1
        zz = sum(dconjg(u(1:N_det,j)) * u(1:N_det,k))
        u(1:N_det,k) = u(1:N_det,k) - zz * u(1:N_det,j)
      enddo
    enddo
    norm = dsqrt(sum(dble(u(1:N_det,k))**2 + dimag(u(1:N_det,k))**2))
    if (norm < o_min) then
      n_dep += 1
      u(1:N_det,k) = (0.d0,0.d0)
      cycle
    endif
    u(1:N_det,k) = u(1:N_det,k) / norm
    n_load += 1
  enddo

  write(6,'(A,I5,A,I5,A,I5,A,I5,A,I10,A,I10)') ' cs_dav_recycle: ', n_load, ' vectors reused of', nv_old, &
      '  (dropped: weight', n_weight, ', dependent', n_dep, ')  N_det', n_old, ' ->', N_det

  deallocate(new_of, q, det_old, vec_old)
  n_old  = 0
  nv_old = 0
end
