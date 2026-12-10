! Real natural orbitals from the complex wave function saved by cs_save_wf
! (program save_natorb_cs). With C = a + i b, the Hermitian density is
! D(a,a) + D(b,b) + i [D(a,b) - D(b,a)]; for real orbitals only its real
! part matters (the imaginary part is antisymmetric), and it is the average of
! the densities of Re(Psi) and Im(Psi): positive, trace N, independent of the
! phase of Psi (cs_natorb_dm hermitian). The c-product density
! D(a,a) - D(b,b) (c_product) and the density of Re(Psi) (real_part) are kept
! for comparison.
!
! cs_natorb_diag chooses how the orbitals are obtained from the density:
!   real_dm     : the real part of the density is diagonalized (real
!                 orthogonal eigenvectors), as above;
!   complex_re  : the complex density itself is diagonalized (Hermitian for
!                 hermitian, complex symmetric for c_product), and the real
!                 orbitals are the real parts of its eigenvectors;
!   complex_abs : same, but each component of an eigenvector is replaced by
!                 its modulus, with the sign of its real part.
! In the two complex modes, the real vectors are made orthonormal by a
! symmetric (Loewdin) orthonormalization in the MO basis.

subroutine get_one_e_dm_mo_cs_states(psi_coef_cs, mode, dm_st)
  use bitmasks
  implicit none
  BEGIN_DOC
! Spin-summed complex one-body density matrices in the MO basis of each state
! of the complex wave function psi_coef_cs (on the current psi_det), not
! normalized:
!   mode 1 (hermitian) : dm_st(p,q,m) = sum_ij C_i^* C_j <i|a^+_p a_q|j>
!   mode 2 (c_product) : dm_st(p,q,m) = sum_ij C_i C_j   <i|a^+_p a_q|j>
!   mode 3 (real_part) : dm_st(p,q,m) = sum_ij a_i a_j   <i|a^+_p a_q|j>
! Mode 1 gives a Hermitian matrix, modes 2 and 3 a symmetric one; the real
! part is the same for dm_st(p,q) and dm_st(q,p) in all modes.
  END_DOC
  complex*16, intent(in)         :: psi_coef_cs(N_det,N_states)
  integer, intent(in)            :: mode
  complex*16, intent(out)        :: dm_st(mo_num,mo_num,N_states)

  integer                        :: j,l,m,k_a,k_b
  integer                        :: occ(N_int*bit_kind_size,2)
  complex*16                     :: ck, f
  double precision               :: phase
  integer                        :: h1,h2,p1,p2, degree
  integer(bit_kind)              :: tmp_det(N_int,2), tmp_det2(N_int)
  integer                        :: exc(0:2,2),n_occ(2)
  integer                        :: krow, kcol, lrow, lcol
  complex*16, allocatable        :: tmp(:,:,:)
  complex*16, allocatable        :: vals(:,:), vals_t(:,:)

  PROVIDE psi_det psi_bilinear_matrix_rows psi_bilinear_matrix_transp_rows

  allocate(vals(N_det,N_states), vals_t(N_det,N_states))
  call get_psi_bilinear_matrix_values_cs(psi_coef_cs, vals)
  call get_psi_bilinear_matrix_transp_values_cs(psi_coef_cs, vals_t)

  dm_st = (0.d0,0.d0)
  !$OMP PARALLEL DEFAULT(NONE)                                        &
      !$OMP PRIVATE(j,k_a,k_b,l,m,occ,ck,f,phase,h1,h2,p1,p2,degree,exc, &
      !$OMP  tmp, n_occ, krow, kcol, lrow, lcol, tmp_det, tmp_det2)     &
      !$OMP SHARED(N_int,N_states,elec_alpha_num,elec_beta_num,dm_st,N_det, &
      !$OMP  mo_num,psi_bilinear_matrix_rows,psi_bilinear_matrix_columns,  &
      !$OMP  psi_bilinear_matrix_transp_rows, psi_bilinear_matrix_transp_columns, &
      !$OMP  psi_det_alpha_unique, psi_det_beta_unique, vals, vals_t, mode)
  allocate(tmp(mo_num,mo_num,N_states))

  ! alpha part: fixed beta string, single alpha excitations. For the pair
  ! (k,l) with |l> = a^+_p1 a_h1 |k> (times phase), the element (h1,p1)
  ! gets w(C_k,C_l) and the element (p1,h1) gets w(C_l,C_k)
  tmp = (0.d0,0.d0)
  !$OMP DO SCHEDULE(guided)
  do k_a=1,N_det
    krow = psi_bilinear_matrix_rows(k_a)
    kcol = psi_bilinear_matrix_columns(k_a)
    tmp_det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
    tmp_det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)
    call bitstring_to_list_ab(tmp_det, occ, n_occ, N_int)
    do m=1,N_states
      ck = vals(k_a,m)
      call cs_natorb_weight_c(mode, ck, ck, f)
      do l=1,elec_alpha_num
        j = occ(l,1)
        tmp(j,j,m) += f
      enddo
    enddo
    if (k_a == N_det) cycle
    l = k_a+1
    lrow = psi_bilinear_matrix_rows(l)
    lcol = psi_bilinear_matrix_columns(l)
    do while ( lcol == kcol )
      tmp_det2(:) = psi_det_alpha_unique(:, lrow)
      call get_excitation_degree_spin(tmp_det(1,1),tmp_det2,degree,N_int)
      if (degree == 1) then
        exc = 0
        call get_single_excitation_spin(tmp_det(1,1),tmp_det2,exc,phase,N_int)
        call decode_exc_spin(exc,h1,p1,h2,p2)
        do m=1,N_states
          call cs_natorb_weight_c(mode, vals(k_a,m), vals(l,m), f)
          tmp(h1,p1,m) += f * phase
          call cs_natorb_weight_c(mode, vals(l,m), vals(k_a,m), f)
          tmp(p1,h1,m) += f * phase
        enddo
      endif
      l = l+1
      if (l>N_det) exit
      lrow = psi_bilinear_matrix_rows(l)
      lcol = psi_bilinear_matrix_columns(l)
    enddo
  enddo
  !$OMP END DO NOWAIT
  !$OMP CRITICAL
  dm_st(:,:,:) = dm_st(:,:,:) + tmp(:,:,:)
  !$OMP END CRITICAL

  ! beta part: fixed alpha string, single beta excitations
  tmp = (0.d0,0.d0)
  !$OMP DO SCHEDULE(guided)
  do k_b=1,N_det
    krow = psi_bilinear_matrix_transp_rows(k_b)
    kcol = psi_bilinear_matrix_transp_columns(k_b)
    tmp_det(1:N_int,1) = psi_det_alpha_unique(1:N_int,krow)
    tmp_det(1:N_int,2) = psi_det_beta_unique (1:N_int,kcol)
    call bitstring_to_list_ab(tmp_det, occ, n_occ, N_int)
    do m=1,N_states
      ck = vals_t(k_b,m)
      call cs_natorb_weight_c(mode, ck, ck, f)
      do l=1,elec_beta_num
        j = occ(l,2)
        tmp(j,j,m) += f
      enddo
    enddo
    if (k_b == N_det) cycle
    l = k_b+1
    lrow = psi_bilinear_matrix_transp_rows(l)
    lcol = psi_bilinear_matrix_transp_columns(l)
    do while ( lrow == krow )
      tmp_det2(:) = psi_det_beta_unique(:, lcol)
      call get_excitation_degree_spin(tmp_det(1,2),tmp_det2,degree,N_int)
      if (degree == 1) then
        exc = 0
        call get_single_excitation_spin(tmp_det(1,2),tmp_det2,exc,phase,N_int)
        call decode_exc_spin(exc,h1,p1,h2,p2)
        do m=1,N_states
          call cs_natorb_weight_c(mode, vals_t(k_b,m), vals_t(l,m), f)
          tmp(h1,p1,m) += f * phase
          call cs_natorb_weight_c(mode, vals_t(l,m), vals_t(k_b,m), f)
          tmp(p1,h1,m) += f * phase
        enddo
      endif
      l = l+1
      if (l>N_det) exit
      lrow = psi_bilinear_matrix_transp_rows(l)
      lcol = psi_bilinear_matrix_transp_columns(l)
    enddo
  enddo
  !$OMP END DO NOWAIT
  !$OMP CRITICAL
  dm_st(:,:,:) = dm_st(:,:,:) + tmp(:,:,:)
  !$OMP END CRITICAL
  deallocate(tmp)
  !$OMP END PARALLEL

  deallocate(vals, vals_t)

end


subroutine get_one_e_dm_mo_real_cs(psi_coef_cs, mode, dm_r, w_im)
  implicit none
  BEGIN_DOC
! Spin-summed real one-body density matrix in the MO basis of the complex
! wave function psi_coef_cs (on the current psi_det), normalized and averaged
! over the states with state_average_weight:
!   mode 1 (hermitian) : sum_ij Re(C_i^* C_j) <i|a^+_p a_q|j> / sum_i |C_i|^2
!   mode 2 (c_product) : sum_ij Re(C_i C_j)   <i|a^+_p a_q|j> / Re(sum_i C_i^2)
!   mode 3 (real_part) : sum_ij a_i a_j       <i|a^+_p a_q|j> / sum_i a_i^2
! w_im(k) : weight of the imaginary part of state k, sum b^2 / sum |C|^2.
  END_DOC
  complex*16, intent(in)         :: psi_coef_cs(N_det,N_states)
  integer, intent(in)            :: mode
  double precision, intent(out)  :: dm_r(mo_num,mo_num)
  double precision, intent(out)  :: w_im(N_states)

  integer                        :: m
  double precision               :: nrm
  complex*16, allocatable        :: dm_st(:,:,:)

  allocate(dm_st(mo_num,mo_num,N_states))
  call get_one_e_dm_mo_cs_states(psi_coef_cs, mode, dm_st)

  ! normalization of each state, then average over the states
  dm_r = 0.d0
  do m=1,N_states
    select case (mode)
      case (1)
        nrm = sum(cdabs(psi_coef_cs(1:N_det,m))**2)
      case (2)
        nrm = dble(sum(psi_coef_cs(1:N_det,m)**2))
      case default
        nrm = sum(dble(psi_coef_cs(1:N_det,m))**2)
    end select
    w_im(m) = sum(dimag(psi_coef_cs(1:N_det,m))**2) / sum(cdabs(psi_coef_cs(1:N_det,m))**2)
    dm_r(:,:) = dm_r(:,:) + dble(dm_st(:,:,m)) * (state_average_weight(m) / nrm)
  enddo
  deallocate(dm_st)

end


subroutine get_one_e_dm_mo_complex_cs(psi_coef_cs, mode, dm_c, w_im)
  implicit none
  BEGIN_DOC
! Spin-summed complex one-body density matrix in the MO basis of the complex
! wave function psi_coef_cs (on the current psi_det), normalized so that its
! trace is the number of electrons, and averaged over the states with
! state_average_weight:
!   mode 1 (hermitian) : sum_ij C_i^* C_j <i|a^+_p a_q|j> / sum_i |C_i|^2  (Hermitian)
!   mode 2 (c_product) : sum_ij C_i C_j   <i|a^+_p a_q|j> / sum_i C_i^2    (complex symmetric)
! w_im(k) : weight of the imaginary part of state k, sum b^2 / sum |C|^2.
  END_DOC
  complex*16, intent(in)         :: psi_coef_cs(N_det,N_states)
  integer, intent(in)            :: mode
  complex*16, intent(out)        :: dm_c(mo_num,mo_num)
  double precision, intent(out)  :: w_im(N_states)

  integer                        :: m
  complex*16                     :: nrm
  complex*16, allocatable        :: dm_st(:,:,:)

  if (mode /= 1 .and. mode /= 2) then
    print *, irp_here, ': complex density only for hermitian (1) or c_product (2), mode = ', mode
    stop 1
  endif
  allocate(dm_st(mo_num,mo_num,N_states))
  call get_one_e_dm_mo_cs_states(psi_coef_cs, mode, dm_st)

  dm_c = (0.d0,0.d0)
  do m=1,N_states
    if (mode == 1) then
      nrm = dcmplx(sum(cdabs(psi_coef_cs(1:N_det,m))**2), 0.d0)
    else
      nrm = sum(psi_coef_cs(1:N_det,m)**2)
    endif
    w_im(m) = sum(dimag(psi_coef_cs(1:N_det,m))**2) / sum(cdabs(psi_coef_cs(1:N_det,m))**2)
    dm_c(:,:) = dm_c(:,:) + dm_st(:,:,m) * (state_average_weight(m) / nrm)
  enddo
  deallocate(dm_st)

end


subroutine cs_natorb_weight_c(mode, ci, cj, f)
  implicit none
  BEGIN_DOC
! Weight of the pair of coefficients (C_i, C_j) in the density matrix of
! get_one_e_dm_mo_cs_states: C_i^* C_j, C_i C_j or Re(C_i) Re(C_j).
  END_DOC
  integer, intent(in)            :: mode
  complex*16, intent(in)         :: ci, cj
  complex*16, intent(out)        :: f
  select case (mode)
    case (1)
      f = dconjg(ci)*cj
    case (2)
      f = ci*cj
    case default
      f = dcmplx(dble(ci)*dble(cj), 0.d0)
  end select
end


subroutine cs_natorb_from_complex_dm(dm_c, mode, rmode, degen_tol, occ_re, occ_im, R)
  implicit none
  BEGIN_DOC
! Real orbitals (columns of R, in the current MO basis, orthonormal) from the
! eigenvectors of the complex density dm_c, sorted by decreasing Re(occupation).
!
! mode 1 : dm_c Hermitian, unitary eigenvectors (zheev), real occupations.
! mode 2 : dm_c complex symmetric, c-normalized eigenvectors (zgeev, v^T v = 1),
!          complex occupations.
!
! Each eigenvector v is first multiplied by the phase that makes v^T v real
! and positive, which is the phase that maximizes the norm of its real part
! (a c-normalized vector already has it). Then
!   rmode 1 (complex_re)  : u = Re(v)
!   rmode 2 (complex_abs) : u_p = sign(Re v_p) |v_p|
!   rmode 3 (complex_svd) : sequential SVD, see below
! Eigenvalues closer than degen_tol form a degenerate group, in which the
! eigenvectors are arbitrary combinations (e.g. p_x + i p_y): the group is
! replaced by the real orthonormal basis closest to it, the left singular
! vectors of [Re V, Im V] with the largest singular values (for a single
! vector this is the direction of Re(v) above). Finally R = U (U^T U)^(-1/2).
!
! rmode 3: the groups (single vectors included) are taken one after the other
! in the order of decreasing Re(occupation). For a group of ng vectors V_G,
! M = (1 - Q Q^T) [Re V_G, Im V_G], where the columns of Q are the real
! orbitals already built, and the group gets the ng left singular vectors of M
! with the largest singular values. For a single vector v, the first one is
! the real unit vector u maximizing |u^T v|^2 in the orthogonal complement of
! the previous orbitals, independent of the phase of v: without the projector
! it is the direction of Re(v) of rmode 1, so rmode 3 differs from rmode 1 by
! the orthonormalization (sequential, the most occupied orbitals are kept as
! close as possible to the complex ones, instead of symmetric). The orbitals
! are orthonormal by construction (the final symmetric orthonormalization is
! then the identity up to rounding). Printed: captured weight
! sigma_k^2 / <|v|^2>_G, i.e. |u^T v|^2/|v|^2 for a single vector (1: the
! complex orbital is real up to a phase and orthogonal to the previous ones).
  END_DOC
  complex*16, intent(in)         :: dm_c(mo_num,mo_num)
  integer, intent(in)            :: mode
  integer, intent(in)            :: rmode
  double precision, intent(in)   :: degen_tol
  double precision, intent(out)  :: occ_re(mo_num), occ_im(mo_num)
  double precision, intent(out)  :: R(mo_num,mo_num)

  integer                        :: n, i, j, k, p, i0, info, lwork, ng, n_group, it
  complex*16                     :: s, ph
  double precision               :: x, re_frac_min, smin, vnorm2
  complex*16, allocatable        :: A(:,:), V(:,:), w(:), work(:), vl(:,:), vsrt(:,:)
  double precision, allocatable  :: ev(:), rwork(:), key(:), U(:,:), M(:,:), Us(:,:), D(:), Vt(:,:)
  double precision, allocatable  :: S2(:,:), S2vec(:,:), S2val(:), Sm12(:,:), re_frac(:)
  double precision, allocatable  :: capt(:), QtM(:,:)
  integer, allocatable           :: iorder(:)

  n = mo_num
  if (rmode < 1 .or. rmode > 3) then
    print *, irp_here, ': rmode must be 1 (Re), 2 (signed modulus) or 3 (sequential SVD), rmode = ', rmode
    stop 1
  endif
  allocate(A(n,n), V(n,n), w(n), vsrt(n,n), key(n), iorder(n), U(n,n), re_frac(n), capt(n))
  capt = -1.d0

  ! 1. Eigenpairs
  if (mode == 1) then
    allocate(ev(n))
    call lapack_diag_complex(ev, V, dm_c, n, n)
    do i=1,n
      w(i) = dcmplx(ev(i), 0.d0)
    enddo
    deallocate(ev)
  else
    A = dm_c
    allocate(vl(1,1), rwork(2*n), work(1))
    lwork = -1
    call zgeev('N', 'V', n, A, n, w, vl, 1, V, n, work, lwork, rwork, info)
    lwork = max(1, int(dble(work(1))))
    deallocate(work)
    allocate(work(lwork))
    call zgeev('N', 'V', n, A, n, w, vl, 1, V, n, work, lwork, rwork, info)
    if (info /= 0) then
      print *, irp_here, ': zgeev failed, info = ', info
      stop 1
    endif
    deallocate(vl, rwork, work)
    ! c-normalization v^T v = 1
    do i=1,n
      s = sum(V(:,i)**2)
      if (cdabs(s) < 1.d-8) then
        write(*,'(A,I5,A,ES10.2)') ' Warning: eigenvector ', i, ' nearly self-orthogonal, |v^T v| = ', cdabs(s)
      endif
      V(:,i) = V(:,i) / sqrt(s)
    enddo
  endif

  ! 2. Sort by decreasing real part of the occupation
  do i=1,n
    key(i) = -dble(w(i))
    iorder(i) = i
  enddo
  call dsort(key, iorder, n)
  do i=1,n
    vsrt(:,i) = V(:,iorder(i))
    occ_re(i) = dble(w(iorder(i)))
    occ_im(i) = dimag(w(iorder(i)))
  enddo

  ! 3. Phase making v^T v real positive (maximal real part)
  do i=1,n
    s = sum(vsrt(:,i)**2)
    if (cdabs(s) > 1.d-300) then
      ph = sqrt(dconjg(s) / cdabs(s))
      vsrt(:,i) = vsrt(:,i) * ph
    endif
    re_frac(i) = sum(dble(vsrt(:,i))**2) / sum(cdabs(vsrt(:,i))**2)
  enddo

  ! 4. Real vectors, group by group
  n_group = 0
  i0 = 1
  do while (i0 <= n)
    ng = 1
    do while (i0+ng <= n)
      if (cdabs(dcmplx(occ_re(i0+ng)-occ_re(i0+ng-1), occ_im(i0+ng)-occ_im(i0+ng-1))) >= degen_tol) exit
      ng = ng+1
    enddo
    if (rmode == 3) then
      ! Sequential SVD: projection out of the orbitals 1..i0-1 already built
      allocate(M(n,2*ng), Us(n,min(n,2*ng)), D(min(n,2*ng)), Vt(2*ng,2*ng))
      vnorm2 = 0.d0
      do k=1,ng
        M(:,k)    = dble (vsrt(:,i0+k-1))
        M(:,ng+k) = dimag(vsrt(:,i0+k-1))
        vnorm2 = vnorm2 + sum(cdabs(vsrt(:,i0+k-1))**2)
      enddo
      vnorm2 = vnorm2 / dble(ng)
      if (i0 > 1) then
        allocate(QtM(i0-1,2*ng))
        do it=1,2   ! twice: classical Gram-Schmidt made stable
          call dgemm('T','N', i0-1, 2*ng, n, 1.d0, U, n, M, n, 0.d0, QtM, i0-1)
          call dgemm('N','N', n, 2*ng, i0-1, -1.d0, U, n, QtM, i0-1, 1.d0, M, n)
        enddo
        deallocate(QtM)
      endif
      call svd(M, n, Us, n, D, Vt, 2*ng, n, 2*ng)
      if (D(ng) < 1.d-10) then
        print *, irp_here, ': complex orbitals ', i0, ' to ', i0+ng-1, &
                 ' nearly in the span of the previous real orbitals, singular value ', D(ng)
        stop 1
      endif
      do k=1,ng
        U(:,i0+k-1) = Us(:,k)
        capt(i0+k-1) = D(k)**2 / vnorm2
      enddo
      if (ng > 1) then
        n_group += 1
        write(*,'(A,I4,A,I4,A,F14.10,A,ES10.2)') ' Degenerate group of ', ng, ' orbitals from ', i0, &
             ', occupation ', occ_re(i0), ', smallest kept singular value ', D(ng)
      endif
      deallocate(M, Us, D, Vt)
    else if (ng == 1) then
      if (rmode == 2) then
        do p=1,n
          U(p,i0) = sign(cdabs(vsrt(p,i0)), dble(vsrt(p,i0)))
        enddo
      else
        U(:,i0) = dble(vsrt(:,i0))
      endif
    else
      n_group += 1
      allocate(M(n,2*ng), Us(n,min(n,2*ng)), D(min(n,2*ng)), Vt(2*ng,2*ng))
      do k=1,ng
        M(:,k)    = dble (vsrt(:,i0+k-1))
        M(:,ng+k) = dimag(vsrt(:,i0+k-1))
      enddo
      call svd(M, n, Us, n, D, Vt, 2*ng, n, 2*ng)
      do k=1,ng
        U(:,i0+k-1) = Us(:,k)
      enddo
      write(*,'(A,I4,A,I4,A,F14.10,A,ES10.2)') ' Degenerate group of ', ng, ' orbitals from ', i0, &
           ', occupation ', occ_re(i0), ', smallest kept singular value ', D(ng)
      deallocate(M, Us, D, Vt)
    endif
    i0 = i0 + ng
  enddo

  ! 5. Loewdin orthonormalization in the MO basis: R = U (U^T U)^(-1/2)
  do i=1,n
    x = sqrt(sum(U(:,i)**2))
    if (x < 1.d-12) then
      print *, irp_here, ': null real vector for orbital ', i
      stop 1
    endif
    U(:,i) = U(:,i) / x
  enddo
  allocate(S2(n,n), S2vec(n,n), S2val(n), Sm12(n,n))
  call dgemm('T','N', n, n, n, 1.d0, U, n, U, n, 0.d0, S2, n)
  x = 0.d0
  do j=1,n
    do i=1,n
      if (i /= j) x = max(x, dabs(S2(i,j)))
    enddo
  enddo
  call lapack_diag(S2val, S2vec, S2, n, n)
  smin = minval(S2val)
  write(*,'(A,ES10.2,A,ES10.2)') ' Real vectors before orthonormalization: max |overlap| = ', x, &
                                 ', smallest eigenvalue of the overlap = ', smin
  if (smin < 1.d-10) then
    print *, irp_here, ': real vectors linearly dependent, cannot orthonormalize'
    stop 1
  endif
  do j=1,n
    S2vec(:,j) = S2vec(:,j) / sqrt(sqrt(S2val(j)))
  enddo
  call dgemm('N','T', n, n, n, 1.d0, S2vec, n, S2vec, n, 0.d0, Sm12, n)
  call dgemm('N','N', n, n, n, 1.d0, U, n, Sm12, n, 0.d0, R, n)

  re_frac_min = minval(re_frac)
  write(*,'(A,F12.8,A,I4)') ' Smallest weight of the real part of an eigenvector = ', re_frac_min, &
                            ' ; degenerate groups: ', n_group
  if (rmode == 3) then
    write(*,'(A,F12.8)') ' Smallest captured weight (sequential SVD) = ', minval(capt)
  endif

  write(*,'(A)') ' ====== ================ ================ ============ ============'
  write(*,'(A)') '   MO     Re occupation    Im occupation   |Re v|^2/|v|^2  captured'
  write(*,'(A)') ' ====== ================ ================ ============ ============'
  do i=1,n
    if (rmode == 3) then
      write(*,'(I7,1X,F16.10,1X,ES16.6,1X,F12.8,1X,F12.8)') i, occ_re(i), occ_im(i), re_frac(i), capt(i)
    else
      write(*,'(I7,1X,F16.10,1X,ES16.6,1X,F12.8,1X,A12)') i, occ_re(i), occ_im(i), re_frac(i), '-'
    endif
  enddo
  write(*,'(A)') ' ====== ================ ================ ============ ============'

  deallocate(A, V, w, vsrt, key, iorder, U, re_frac, capt, S2, S2vec, S2val, Sm12)

end
