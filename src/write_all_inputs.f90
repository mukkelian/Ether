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

! Description
! Writes all input file to screen

	subroutine write_all_inputs()

	use init

	implicit none

	call write_to_screen('in.ether', -1)
	if(J_exchange_present) call write_to_screen('j_exchange', -1)
	if(J_iso) call write_to_screen('J_iso', -1)
	if(J_ani) call write_to_screen('J_ani', -1)
	if(J_prime) call write_to_screen('J_prime', -1)
	if(DMI) call write_to_screen('DMI', -1)
	if(sia) call write_to_screen('single_ion_anisotropy', -1)
	if(staggered) call write_to_screen('staggered', -1)
	if(am) call write_to_screen('grid.out', -1)

	end subroutine write_all_inputs

