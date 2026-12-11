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

	! Give staggered magnetisation using sub-lattices

	subroutine get_susl(stag_usl)

	use init, only: dp, sl, ion, s, stgg_ion, total_ions, lattice_per_unit_cell, sc
	use omp_lib

	implicit none

	integer :: i
	real(dp), intent(out) :: stag_usl(3, lattice_per_unit_cell)

	stag_usl = 0.0_dp

	!$OMP PARALLEL DEFAULT(SHARED) PRIVATE(i) &
	!$OMP& REDUCTION(+:stag_usl)
	!$OMP DO SCHEDULE(DYNAMIC)
	do i = 1, total_ions
		stag_usl(1:3, int(stgg_ion(i))) = stag_usl(1:3, int(stgg_ion(i))) + &
			ion(1:3, i)*s(int(ion(4, i)))
	end do
	!$OMP END DO
	!$OMP END PARALLEL

	stag_usl = stag_usl/product(sc)

	end subroutine get_susl
