module sparse_h_cs_module

  ! Sparse CS Hamiltonian kept in memory during a diagonalization
  ! (cs_dav_sparse_h, see sparse_h_cs.irp.f). Rows and columns in the order of
  ! psi_bilinear_matrix. Full rows (H is symmetric, both triangles are stored)
  ! in the compressed row format, without the diagonal.

  logical                       :: shc_stored  = .False.
  logical                       :: shc_checked = .False.
  integer                       :: shc_n = 0

  integer*8, allocatable        :: shc_h_ptr(:), shc_t_ptr(:), shc_s_ptr(:)
  integer, allocatable          :: shc_h_col(:), shc_t_col(:), shc_s_col(:)

  double precision, allocatable :: shc_h_val(:)   ! <i|H|j> (real)
  complex*16, allocatable       :: shc_t_val(:)   ! (e^{-i theta}-1) <i|T|j>, single excitations
  real, allocatable             :: shc_s_val(:)   ! <i|S2|j>
  complex*16, allocatable       :: shc_h_diag(:)  ! <i|H|i> + (e^{-i theta}-1) <i|T|i>
  double precision, allocatable :: shc_s_diag(:)  ! <i|S2|i>

end module sparse_h_cs_module
