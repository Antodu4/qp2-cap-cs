subroutine cs_dav_basis_info(action, n_blocks, can_grow)
  implicit none
  BEGIN_DOC
  ! Size of the basis of the last call of the complex Davidson (cs_dav_2), for
  ! the retries of diagonalize_ci_cs with cs_dav_grow.
  !
  ! action = 'set' : called by davidson_cs2_hjj
  ! action = 'get' : called by diagonalize_ci_cs
  !
  ! n_blocks : number of blocks of N_states_diag vectors of the basis
  !
  ! can_grow : .false. if the basis was limited by the memory or by the number
  !            of determinants, and not by davidson_sze_max
  END_DOC
  character*(*), intent(in) :: action
  integer, intent(inout)    :: n_blocks
  logical, intent(inout)    :: can_grow

  integer, save             :: n_blocks_last = 0
  logical, save             :: can_grow_last = .False.

  if (action == 'set') then
    n_blocks_last = n_blocks
    can_grow_last = can_grow
  else
    n_blocks = n_blocks_last
    can_grow = can_grow_last
  endif
end
