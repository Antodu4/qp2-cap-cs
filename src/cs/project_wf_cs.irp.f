! Projection of the saved complex wave function onto rotated MOs
! (save_natorb_cs with cs_natorb_project_wf).
!
! The new MOs are a real orthogonal rotation of the previous ones,
!   phi_p^new = sum_q phi_q^old U(q,p),   U = C_old^T S_AO C_new,
! so that <phi_p^new|phi_q^old> = U(q,p) and, for two determinants written as
! an alpha string times a beta string,
!   <D_I^new|D_J^old> = det U(occ_a(J),occ_a(I)) * det U(occ_b(J),occ_b(I)).
! With the bilinear form C(J_a,J_b) of the wave function, the projection onto
! a list of new determinants is
!   C_new(I_a,I_b) = sum_{J_a,J_b} A_a(I_a,J_a) C(J_a,J_b) A_b(I_b,J_b),
! evaluated on the target determinants only. In the full CI space it would be
! exact (U is orthogonal); on a truncated list it is the orthogonal projection
! onto the span of the list, and the Hermitian weight it keeps is printed.


subroutine cs_wf_project_rotation(n, det, coef, mo_coef_old, min_weight)
  use bitmasks
  implicit none
  BEGIN_DOC
! Projects the complex wave function (det, coef) expressed on the MOs
! mo_coef_old onto the current MOs (mo_coef, a rotation of mo_coef_old) and
! saves it in the cs group of the EZFIO with the current mo_label, in place of
! the saved one: the per-theta CS-CIPSI can then restart from it
! (cs_restart_wf). Target determinants: those of det (same occupation strings)
! and their images by the permutation of orbitals of maximum overlap
! (cs_proj_orbital_permutation), added for every determinant so that the list
! stays spin-complete when det is. Coefficients c-normalized; theta and
! energies of the saved wave function kept. A warning is printed when the
! Hermitian weight kept by the projection is lower than min_weight for a state.
  END_DOC
  integer, intent(in)            :: n
  integer(bit_kind), intent(in)  :: det(N_int,2,n)
  complex*16, intent(in)         :: coef(n,N_states)
  double precision, intent(in)   :: mo_coef_old(ao_num,mo_num), min_weight

  integer                        :: i, j, k, s, ib, n_perm, n_new, ne_a, ne_b
  integer                        :: na_old, nb_old, na_new, nb_new
  integer                        :: sigma(mo_num)
  double precision               :: t0, t1, ortho_err, u_min, mem_gb
  double precision, allocatable  :: U(:,:), tmp(:,:), A_a(:,:), A_b(:,:), At_a(:,:)
  double precision, allocatable  :: norm_old(:), norm_new(:), w(:)
  integer(bit_kind), allocatable :: str(:,:), str_u(:,:), str_a(:,:), str_b(:,:), det_new(:,:,:)
  integer, allocatable           :: idx_a(:), idx_b(:), idx_old_a(:), idx_old_b(:)
  integer, allocatable           :: occ_old_a(:,:), occ_old_b(:,:), occ_new_a(:,:), occ_new_b(:,:)
  integer, allocatable           :: pair_a(:), pair_b(:), iorder(:)
  integer*8, allocatable         :: key(:)
  integer*8                      :: last
  complex*16, allocatable        :: T(:,:,:), coef_new(:,:)
  complex*16                     :: z, acc

  call wall_time(t0)
  ne_a = elec_alpha_num
  ne_b = elec_beta_num

  ! Rotation U = C_old^T S C_new and its orthogonality
  allocate(U(mo_num,mo_num), tmp(ao_num,mo_num))
  call dgemm('N','N', ao_num, mo_num, ao_num, 1.d0, ao_overlap, size(ao_overlap,1), &
             mo_coef, size(mo_coef,1), 0.d0, tmp, size(tmp,1))
  call dgemm('T','N', mo_num, mo_num, ao_num, 1.d0, mo_coef_old, size(mo_coef_old,1), &
             tmp, size(tmp,1), 0.d0, U, size(U,1))
  deallocate(tmp)
  allocate(tmp(mo_num,mo_num))
  call dgemm('T','N', mo_num, mo_num, mo_num, 1.d0, U, size(U,1), U, size(U,1), 0.d0, tmp, size(tmp,1))
  ortho_err = 0.d0
  do j=1,mo_num
    tmp(j,j) = tmp(j,j) - 1.d0
    do i=1,mo_num
      ortho_err = max(ortho_err, dabs(tmp(i,j)))
    enddo
  enddo
  deallocate(tmp)

  call cs_proj_orbital_permutation(U, sigma, n_perm, u_min)
  write(*,'(A)') ' Projection of the saved CS wave function onto the new MOs (cs_natorb_project_wf)'
  write(*,'(A,ES10.2,A,I6,A,F10.6)') ' Rotation: max |U^T U - 1| = ', ortho_err, &
      '   orbitals permuted = ', n_perm, '   min |U(q,sigma(q))| = ', u_min

  ! Alpha and beta strings: those of det (1..n) and their images (n+1..2n).
  ! Old strings (columns of A): unique strings of 1..n, numbered by idx_old_*.
  ! New strings (rows of A, target list): unique strings of 1..2n, numbered
  ! by idx_* and kept in str_a / str_b to build the target determinants.
  allocate(str(N_int,2*n), str_u(N_int,2*n), str_a(N_int,2*n), str_b(N_int,2*n))
  allocate(idx_a(2*n), idx_b(2*n), idx_old_a(n), idx_old_b(n))
  do k=1,2
    do i=1,n
      str(:,i) = det(:,k,i)
      call cs_proj_permute_string(det(1,k,i), sigma, str(1,n+i))
    enddo
    if (k == 1) then
      call cs_proj_unique_strings(n, str, na_old, str_u, idx_old_a)
      allocate(occ_old_a(max(ne_a,1),na_old))
      call cs_proj_occupations(na_old, str_u, ne_a, occ_old_a)
      call cs_proj_unique_strings(2*n, str, na_new, str_a, idx_a)
      allocate(occ_new_a(max(ne_a,1),na_new))
      call cs_proj_occupations(na_new, str_a, ne_a, occ_new_a)
    else
      call cs_proj_unique_strings(n, str, nb_old, str_u, idx_old_b)
      allocate(occ_old_b(max(ne_b,1),nb_old))
      call cs_proj_occupations(nb_old, str_u, ne_b, occ_old_b)
      call cs_proj_unique_strings(2*n, str, nb_new, str_b, idx_b)
      allocate(occ_new_b(max(ne_b,1),nb_new))
      call cs_proj_occupations(nb_new, str_b, ne_b, occ_new_b)
    endif
  enddo
  deallocate(str, str_u)

  ! Target determinants: unique pairs (alpha, beta) of the 2n strings
  allocate(key(2*n), iorder(2*n))
  do i=1,2*n
    key(i) = int(idx_a(i)-1,8)*int(nb_new,8) + int(idx_b(i),8)
    iorder(i) = i
  enddo
  call i8sort(key, iorder, 2*n)
  allocate(pair_a(2*n), pair_b(2*n))
  n_new = 0
  last = -1_8
  do i=1,2*n
    if (key(i) /= last) then
      n_new += 1
      pair_a(n_new) = idx_a(iorder(i))
      pair_b(n_new) = idx_b(iorder(i))
      last = key(i)
    endif
  enddo
  deallocate(key, iorder)

  ! A_a and its transpose, A_b, T
  mem_gb = 8.d0*(2.d0*dble(na_new)*dble(na_old) + dble(nb_new)*dble(nb_old)) &
         + 16.d0*dble(na_old)*dble(nb_new)*dble(N_states)
  mem_gb = mem_gb / 1024.d0**3
  write(*,'(A,I10,A,I10,A,I8,A,I8,A,I8,A,I8,A,F8.2,A)') ' Determinants: ', n, ' ->', n_new, &
      '   alpha strings ', na_old, ' ->', na_new, '   beta strings ', nb_old, ' ->', nb_new, &
      '   memory ', mem_gb, ' GB'
  if (mem_gb > 0.5d0*dble(qp_max_mem)) then
    print *, 'cs_wf_project_rotation: not enough memory for the projection (wave function too large)'
    stop 1
  endif

  ! Overlaps of the strings: A(I_new,J_old) = det U(occ_old(J),occ_new(I))
  allocate(A_a(na_new,na_old), A_b(nb_new,nb_old))
  call cs_proj_string_overlaps(U, ne_a, na_new, occ_new_a, na_old, occ_old_a, A_a)
  call cs_proj_string_overlaps(U, ne_b, nb_new, occ_new_b, nb_old, occ_old_b, A_b)

  ! T(J_a,I_b) = sum_{J_b} C(J_a,J_b) A_b(I_b,J_b)
  allocate(T(na_old,nb_new,N_states))
  T = (0.d0,0.d0)
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(s,i,ib) SCHEDULE(static)
  do ib=1,nb_new
    do s=1,N_states
      do i=1,n
        T(idx_old_a(i),ib,s) = T(idx_old_a(i),ib,s) + A_b(ib,idx_old_b(i)) * coef(i,s)
      enddo
    enddo
  enddo
  !$OMP END PARALLEL DO

  ! C_new(I) = sum_{J_a} A_a(I_a,J_a) T(J_a,I_b)   (A_a transposed: contiguous in J_a)
  deallocate(A_b)
  allocate(At_a(na_old,na_new))
  At_a = transpose(A_a)
  deallocate(A_a)
  allocate(coef_new(n_new,N_states))
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,s,j,acc) SCHEDULE(dynamic,64)
  do i=1,n_new
    do s=1,N_states
      acc = (0.d0,0.d0)
      do j=1,na_old
        acc = acc + At_a(j,pair_a(i)) * T(j,pair_b(i),s)
      enddo
      coef_new(i,s) = acc
    enddo
  enddo
  !$OMP END PARALLEL DO
  deallocate(T, At_a)

  ! Hermitian weight kept by the projection, then c-normalization
  allocate(norm_old(N_states), norm_new(N_states), w(N_states))
  do s=1,N_states
    norm_old(s) = 0.d0
    do i=1,n
      norm_old(s) += cdabs(coef(i,s))**2
    enddo
    norm_new(s) = 0.d0
    z = (0.d0,0.d0)
    do i=1,n_new
      norm_new(s) += cdabs(coef_new(i,s))**2
      z = z + coef_new(i,s)*coef_new(i,s)
    enddo
    w(s) = norm_new(s) / norm_old(s)
    if (cdabs(z) > 1.d-8*norm_new(s)) then
      coef_new(:,s) = coef_new(:,s) / cdsqrt(z)
    else
      coef_new(:,s) = coef_new(:,s) / dsqrt(norm_new(s))
    endif
    write(*,'(A,I3,A,F14.10)') ' State ', s, '   weight kept by the projection = ', w(s)
    if (w(s) < min_weight) then
      write(*,'(A,ES10.2,A)') ' Warning: weight lower than cs_natorb_project_min_weight = ', min_weight, &
          ' (the projected wave function is saved anyway)'
    endif
  enddo

  ! Determinants of the target list
  allocate(det_new(N_int,2,n_new))
  do i=1,n_new
    det_new(:,1,i) = str_a(:,pair_a(i))
    det_new(:,2,i) = str_b(:,pair_b(i))
  enddo

  call cs_wf_write_projected(n_new, det_new, coef_new)
  call wall_time(t1)
  write(*,'(A,I10,A,A,A,F10.2,A)') ' Saved projected CS wave function: N_det = ', n_new, &
      '   mo_label = ', trim(mo_label), '   (', t1-t0, ' s)'

  deallocate(U, str_a, str_b, idx_a, idx_b, idx_old_a, idx_old_b)
  deallocate(occ_old_a, occ_old_b, occ_new_a, occ_new_b, pair_a, pair_b)
  deallocate(coef_new, det_new, norm_old, norm_new, w)

end


subroutine cs_wf_write_projected(n, det, coef)
  use bitmasks
  implicit none
  BEGIN_DOC
! Writes the complex wave function (det, coef) in the cs group of the EZFIO
! with the current mo_label, keeping the theta and the energies of the saved
! one (the energies are those before the projection, for information).
  END_DOC
  integer, intent(in)            :: n
  integer(bit_kind), intent(in)  :: det(N_int,2,n)
  complex*16, intent(in)         :: coef(n,N_states)
  integer*8, allocatable         :: det_save(:,:,:)
  double precision, allocatable  :: coef_save(:,:,:), e_save(:,:)
  integer                        :: i, j, k

  allocate(det_save(N_int,2,n), coef_save(2,n,N_states), e_save(2,N_states))
  call ezfio_get_cs_psi_cs_wf_energy(e_save)
  do i = 1, n
    do j = 1, 2
      do k = 1, N_int
        det_save(k,j,i) = transfer(det(k,j,i),1_8)
      enddo
    enddo
  enddo
  do k = 1, N_states
    do i = 1, n
      coef_save(1,i,k) = dble(coef(i,k))
      coef_save(2,i,k) = dimag(coef(i,k))
    enddo
  enddo
  ! dimensions first: EZFIO checks the array sizes against them
  call ezfio_set_cs_n_det_cs_wf(n)
  call ezfio_set_cs_psi_cs_wf_det(det_save)
  call ezfio_set_cs_psi_cs_wf_coef(coef_save)
  call ezfio_set_cs_psi_cs_wf_energy(e_save)
  call ezfio_set_cs_psi_cs_wf_mo_label(mo_label)
  deallocate(det_save, coef_save, e_save)
end


subroutine cs_proj_orbital_permutation(U, sigma, n_perm, u_min)
  implicit none
  BEGIN_DOC
! Permutation sigma of the orbitals (old q -> new sigma(q)) of maximum
! overlap |U(q,sigma(q))|, by greedy assignment of the largest |U(q,p)| first.
! n_perm: number of orbitals with sigma(q) /= q; u_min: smallest |U(q,sigma(q))|.
  END_DOC
  double precision, intent(in)   :: U(mo_num,mo_num)
  integer, intent(out)           :: sigma(mo_num), n_perm
  double precision, intent(out)  :: u_min
  double precision, allocatable  :: v(:)
  integer, allocatable           :: iorder(:)
  logical, allocatable           :: used_p(:)
  integer                        :: q, p, m, n2

  n2 = mo_num*mo_num
  allocate(v(n2), iorder(n2), used_p(mo_num))
  m = 0
  do p=1,mo_num
    do q=1,mo_num
      m += 1
      v(m) = -dabs(U(q,p))
      iorder(m) = m
    enddo
  enddo
  call dsort(v, iorder, n2)
  sigma = 0
  used_p = .False.
  do m=1,n2
    p = (iorder(m)-1)/mo_num + 1
    q = iorder(m) - (p-1)*mo_num
    if (sigma(q) == 0 .and. .not. used_p(p)) then
      sigma(q) = p
      used_p(p) = .True.
    endif
  enddo
  n_perm = 0
  u_min = 1.d0
  do q=1,mo_num
    if (sigma(q) /= q) n_perm = n_perm + 1
    u_min = min(u_min, dabs(U(q,sigma(q))))
  enddo
  deallocate(v, iorder, used_p)
end


subroutine cs_proj_permute_string(str_in, sigma, str_out)
  use bitmasks
  implicit none
  BEGIN_DOC
! Spin string with each occupied orbital q replaced by sigma(q)
  END_DOC
  integer(bit_kind), intent(in)  :: str_in(N_int)
  integer, intent(in)            :: sigma(mo_num)
  integer(bit_kind), intent(out) :: str_out(N_int)
  integer                        :: list(N_int*bit_kind_size), ne, i

  call bitstring_to_list(str_in, list, ne, N_int)
  do i=1,ne
    list(i) = sigma(list(i))
  enddo
  call list_to_bitstring(str_out, list, ne, N_int)
end


subroutine cs_proj_unique_strings(n, str, n_u, str_u, idx)
  use bitmasks
  implicit none
  BEGIN_DOC
! Unique spin strings of str(:,1:n): str_u(:,1:n_u), and idx(i) the index
! of str(:,i) in str_u. Sorted by spin_det_search_key, the strings of equal
! key being compared bit by bit.
  END_DOC
  integer, intent(in)            :: n
  integer(bit_kind), intent(in)  :: str(N_int,n)
  integer, intent(out)           :: n_u, idx(n)
  integer(bit_kind), intent(out) :: str_u(N_int,n)
  integer*8, external            :: spin_det_search_key
  integer*8, allocatable         :: key(:)
  integer, allocatable           :: iorder(:)
  integer                        :: i, j, first
  logical                        :: found

  allocate(key(n), iorder(n))
  do i=1,n
    key(i) = spin_det_search_key(str(1,i), N_int)
    iorder(i) = i
  enddo
  call i8sort(key, iorder, n)
  n_u = 0
  first = 1
  do i=1,n
    if (i == 1) then
      first = 1
    else if (key(i) /= key(i-1)) then
      first = n_u + 1
    endif
    ! compare with the unique strings of the same key (n_u >= j >= first)
    found = .False.
    do j=first,n_u
      if (all(str_u(:,j) == str(:,iorder(i)))) then
        found = .True.
        idx(iorder(i)) = j
        exit
      endif
    enddo
    if (.not. found) then
      n_u += 1
      str_u(:,n_u) = str(:,iorder(i))
      idx(iorder(i)) = n_u
    endif
  enddo
  deallocate(key, iorder)
end


subroutine cs_proj_occupations(n_u, str_u, ne, occ)
  use bitmasks
  implicit none
  BEGIN_DOC
! Occupied orbitals (increasing order) of the spin strings str_u
  END_DOC
  integer, intent(in)            :: n_u, ne
  integer(bit_kind), intent(in)  :: str_u(N_int,n_u)
  integer, intent(out)           :: occ(max(ne,1),n_u)
  integer                        :: list(N_int*bit_kind_size), m, i

  do i=1,n_u
    call bitstring_to_list(str_u(1,i), list, m, N_int)
    if (m /= ne) then
      print *, 'cs_proj_occupations: string with ', m, ' electrons instead of ', ne
      stop 1
    endif
    if (ne > 0) then
      occ(1:ne,i) = list(1:ne)
    endif
  enddo
end


subroutine cs_proj_string_overlaps(U, ne, n_new, occ_new, n_old, occ_old, A)
  implicit none
  BEGIN_DOC
! A(I,J) = <string I on the new MOs|string J on the old MOs>
!        = det [ U(occ_old(kb,J), occ_new(ka,I)) ]_{ka,kb=1..ne}
! (orbitals in increasing order in both strings, as in the determinants).
  END_DOC
  integer, intent(in)            :: ne, n_new, n_old
  double precision, intent(in)   :: U(mo_num,mo_num)
  integer, intent(in)            :: occ_new(max(ne,1),n_new), occ_old(max(ne,1),n_old)
  double precision, intent(out)  :: A(n_new,n_old)
  double precision, external     :: cs_proj_small_det
  double precision               :: M(max(ne,1),max(ne,1))
  integer                        :: i, j, ka, kb

  if (ne == 0) then
    A = 1.d0
    return
  endif
  !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j,ka,kb,M) SCHEDULE(static)
  do j=1,n_old
    do i=1,n_new
      do kb=1,ne
        do ka=1,ne
          M(ka,kb) = U(occ_old(kb,j), occ_new(ka,i))
        enddo
      enddo
      A(i,j) = cs_proj_small_det(M, ne)
    enddo
  enddo
  !$OMP END PARALLEL DO
end


double precision function cs_proj_small_det(M_in, k)
  implicit none
  BEGIN_DOC
! Determinant of a small k x k real matrix (LU with partial pivoting)
  END_DOC
  integer, intent(in)            :: k
  double precision, intent(in)   :: M_in(k,k)
  double precision               :: M(k,k), piv, f
  integer                        :: i, j, p

  if (k == 1) then
    cs_proj_small_det = M_in(1,1)
    return
  else if (k == 2) then
    cs_proj_small_det = M_in(1,1)*M_in(2,2) - M_in(1,2)*M_in(2,1)
    return
  endif
  M = M_in
  cs_proj_small_det = 1.d0
  do j=1,k
    p = j
    do i=j+1,k
      if (dabs(M(i,j)) > dabs(M(p,j))) p = i
    enddo
    if (M(p,j) == 0.d0) then
      cs_proj_small_det = 0.d0
      return
    endif
    if (p /= j) then
      do i=1,k
        f = M(j,i) ; M(j,i) = M(p,i) ; M(p,i) = f
      enddo
      cs_proj_small_det = -cs_proj_small_det
    endif
    piv = M(j,j)
    cs_proj_small_det = cs_proj_small_det * piv
    do i=j+1,k
      f = M(i,j) / piv
      M(i,j+1:k) = M(i,j+1:k) - f*M(j,j+1:k)
    enddo
  enddo
end
