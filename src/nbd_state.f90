! Ether, a Monte Carlo simulation program, impowers the users to study 
! the thermodynamical properties of spins arranged in any complex 
! lattice network.

! Copyright (C) 2021  Mukesh Kumar Sharma (msharma1@ph.iitr.ac.in)

! This program is free software; you can redistribute it and/or
! modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation; either version 2
! of the License, or (at your option) any later version.

! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.

! You should have received a copy of the GNU General Public License
! along with this program; if not, see https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html

!Description:
! nbd_state: It write/read the neighbourhood states.
!	INPUT arg: mode: r/w (Character)
!	OUTPUT arg: green (logical) tell every thing is fine and correct
!
!	Lines of 'nbd.state':
!	 1-3 : lattice vectors la, lb, lc      4 : s           5 : species
!	   6 : ions (as real)                  7 : species_to_include
!	8-10 : x, y, z                        11 : supercell info
!	12 : no_of_nbd, total_ions, nbd_capacity
!	13 : nn (flattened, as real)
!
!	'w' : only root writes. green = .True. if every array was stored.
!	'r' : every rank reads. green = .True. only if all stored arrays match the
!	      current ones and nn was read completely; nbd_capacity is taken from
!	      the file. Otherwise nn is left untouched and green = .False.

	subroutine nbd_state(mode, green)
	use init, only: dp, nspecies, total_species_to_include, &
		total_ions_per_cell, no_of_nbd, total_ions, s, species, &
		nbd_capacity, nn, x, y, z, abc, ions, root, species_to_include, sc
	implicit none

	character(len=*), intent(in):: mode
	logical, intent(out) :: green

	character(len=*), parameter :: fname = 'nbd.state'
	real(dp), allocatable :: s_dummy(:), &
			x_dummy(:), y_dummy(:), z_dummy(:), &
 			ions_dummy(:), nn_1d(:)
	character(len=len(species)), allocatable :: species_dummy(:)
	character(len=len(species_to_include)), allocatable :: species_to_include_dummy(:)

	integer :: i, j, k, l, m, total_nbd
	real(dp) :: la(3), lb(3), lc(3), dims(3), sc_dummy(3)
	character(len(mode)) :: txt
	logical :: file_present

	green = .FALSE.
	file_present = .FALSE.
	txt = mode
	call lu(txt, txt, "L")

	la = 0.0_dp; lb = 0.0_dp; lc = 0.0_dp

	if(txt=='w') then

	! only one process may write the file
	if(.not.root) return

	green = .True.

	!write lattice parameters
	la(1:3) = abc(1, 1:3)
	lb(1:3) = abc(2, 1:3)
	lc(1:3) = abc(3, 1:3)

	call write_rarrays(txt, fname, 3, la, 1, file_present); green = green.and.file_present
	call write_rarrays(txt, fname, 3, lb, 2, file_present); green = green.and.file_present
	call write_rarrays(txt, fname, 3, lc, 3, file_present); green = green.and.file_present

	!write spins
	call write_rarrays(txt, fname, nspecies, s, 4, file_present); green = green.and.file_present

	!write species
	call write_carrays(txt, fname, nspecies+1, species, 5, file_present); green = green.and.file_present

	!write total numbers of ions
	allocate(ions_dummy(0:nspecies))
	ions_dummy = real(ions, dp)
	call write_rarrays(txt, fname, nspecies+1, ions_dummy, 6, file_present); green = green.and.file_present

	!write species to include
	call write_carrays(txt, fname, total_species_to_include, &
		species_to_include, 7, file_present); green = green.and.file_present

	!write x, y, z coordinates
	call write_rarrays(txt, fname, total_ions_per_cell, x, 8, file_present); green = green.and.file_present
	call write_rarrays(txt, fname, total_ions_per_cell, y, 9, file_present); green = green.and.file_present
	call write_rarrays(txt, fname, total_ions_per_cell, z, 10, file_present); green = green.and.file_present

	! write supercell info
	call write_rarrays(txt, fname, 3, real(sc, dp), 11, file_present); green = green.and.file_present

	!write the dimensions of nn
	dims = real((/no_of_nbd, total_ions, nbd_capacity/), dp)
	call write_rarrays(txt, fname, 3, dims, 12, file_present); green = green.and.file_present

	!write nn
	total_nbd = no_of_nbd*total_ions*(nbd_capacity+1)*2
	allocate(nn_1d(total_nbd))
	m = 0
	do i = 1, no_of_nbd
		do j = 1, total_ions
			do k = 0, nbd_capacity
				do l = 0, 1
					m = m + 1
					nn_1d(m) = real(nn(i, j, k, l), dp)
				end do
			end do
		end do
	end do

	call write_rarrays(txt, fname, total_nbd, nn_1d, 13, file_present); green = green.and.file_present
	deallocate(nn_1d)

	if(root.and..not.green) write(6, *) '==> nbd_state: could not write ', fname

	elseif(txt=='r') then

	allocate(s_dummy(nspecies), species_dummy(0:nspecies), &
			species_to_include_dummy(total_species_to_include), &
			x_dummy(total_ions_per_cell), &
			y_dummy(total_ions_per_cell), &
			z_dummy(total_ions_per_cell), ions_dummy(0:nspecies))

	!read lattice parameters
	call write_rarrays(txt, fname, 3, la, 1, file_present)
	if(.not.file_present) return
	if(any(abc(1, 1:3) .ne. la)) return

	call write_rarrays(txt, fname, 3, lb, 2, file_present)
	if(.not.file_present) return
	if(any(abc(2, 1:3) .ne. lb)) return

	call write_rarrays(txt, fname, 3, lc, 3, file_present)
	if(.not.file_present) return
	if(any(abc(3, 1:3) .ne. lc)) return

	!read spins
	call write_rarrays(txt, fname, nspecies, s_dummy, 4, file_present)
	if(.not.file_present) return
	if(any(s .ne. s_dummy)) return

	!read species
	call write_carrays(txt, fname, nspecies+1, species_dummy, 5, file_present)
	if(.not.file_present) return
	if(any(species .ne. species_dummy)) return

	!read total numbers of ions
	call write_rarrays(txt, fname, nspecies+1, ions_dummy, 6, file_present)
	if(.not.file_present) return
	if(any(ions .ne. nint(ions_dummy))) return

	!read species to include
	call write_carrays(txt, fname, total_species_to_include, &
		species_to_include_dummy, 7, file_present)
	if(.not.file_present) return
	if(any(species_to_include .ne. species_to_include_dummy)) return

	!read x, y, z coordinates
	call write_rarrays(txt, fname, total_ions_per_cell, x_dummy, 8, file_present)
	if(.not.file_present) return
	if(any(x .ne. x_dummy)) return

	call write_rarrays(txt, fname, total_ions_per_cell, y_dummy, 9, file_present)
	if(.not.file_present) return
	if(any(y .ne. y_dummy)) return

	call write_rarrays(txt, fname, total_ions_per_cell, z_dummy, 10, file_present)
	if(.not.file_present) return
	if(any(z .ne. z_dummy)) return

	! read supercell info
	call write_rarrays(txt, fname, 3, sc_dummy, 11, file_present)
	if(.not.file_present) return
	if(any(sc .ne. int(sc_dummy))) return

	!read the dimensions of nn
	call write_rarrays(txt, fname, 3, dims, 12, file_present)
	if(.not.file_present) return
	if(nint(dims(1)) .ne. no_of_nbd) return
	if(nint(dims(2)) .ne. total_ions) return

	!read nn into a temporary array first; touch nn only if that succeeded
	total_nbd = no_of_nbd*total_ions*(nint(dims(3))+1)*2
	allocate(nn_1d(total_nbd))
	call write_rarrays(txt, fname, total_nbd, nn_1d, 13, file_present)
	if(.not.file_present) return

	nbd_capacity = nint(dims(3))
	if (allocated(nn)) deallocate(nn)
	allocate(nn(no_of_nbd, total_ions, 0:nbd_capacity, 0:1))
	m = 0
	do i = 1, no_of_nbd
		do j = 1, total_ions
			do k = 0, nbd_capacity
				do l = 0, 1
					m = m + 1
					nn(i, j, k, l) = nint(nn_1d(m))
				end do
			end do
		end do
	end do
	deallocate(nn_1d)

	if(root) write(6, *) '==> Old ', trim(fname), ' has been read'
	green = .True.

	else
		if(root) write(6,*) 'nbd_state: wrong option--> ',trim(txt)
		if(root) write(6, *) '     continuing from scratch'
	end if
	end subroutine nbd_state
