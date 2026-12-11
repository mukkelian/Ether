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

	subroutine generate_supercell
	
	use init
	
	implicit none

	integer :: i, j, k, l, s_count

	real(dp), allocatable :: atom(:, :), ar(:, :)
	real(dp) :: sx, sy, sz, rnum

	! SAVING DETAILS OF ATOMS PRESENT IN STRUCTURE FILE
	allocate(atom(total_ions_per_cell, 0:total_info))
	atom = 0
	atomic_details: do k = 1, nspecies
		do i = int(sum(ions(0:k-1)))+1, int(sum(ions(0:k)))

			atom(i,0) = i			! atom no.
			if(Ising) then
				atom(i, 3) = (-1)**(i)
			else
				if (angle.eqv..FALSE.) then
					call George_Marsaglia(sx, sy, sz)
					atom(i, 3) = sz	! S(z)
					atom(i, 1) = sx	! S(x)
					atom(i, 2) = sy	! S(y)
					atom(i, 5) = 0	! phi value
				else

					call get_random_num(-real(1, dp), real(1, dp), rnum)
					atom(i, 3) = rnum						! S(z)
					call get_random_num(real(0, dp), 2*pi, rnum)
          				atom(i, 1) = sqrt(real(1, dp)-(atom(i, 3)**2))*cos(rnum)	! S(x)
					atom(i, 2) = sqrt(real(1, dp)-(atom(i, 3)**2))*sin(rnum)	! S(y)
					atom(i, 5) = rnum					! phi value
				end if
			endif
			atom(i, 4) = k		! tag for element
			atom(i, 6) = x(i)	! x
			atom(i, 7) = y(i)	! y
			atom(i, 8) = z(i)	! z

 		enddo
	enddo atomic_details

	! FILTRATION OF SPECIES FOR CALC.
	s_count = 0;
        allocate(included_species_ID(total_species_to_include))
	do i = 1, total_species_to_include
		do j =1, nspecies
			if (species_to_include(i).eq.species(j)) then
				s_count = s_count + ions(j)
                                included_species_ID(i) = j
			end if
		end do
	end do

	allocate(ar(s_count, 0:total_info))
	ar = 0

	! Getting total lattice per unit cell, which will be used for MC calculations
	lattice_per_unit_cell = 0
	inclusion : do i = 1, total_species_to_include
		do j = 1, nspecies
			
		if (species_to_include(i).eq.species(j)) then
		do k = sum(ions(0:j-1))+1, sum(ions(0:j))
			lattice_per_unit_cell = lattice_per_unit_cell +1	! Counting included ions
			do l = 0, 8
			ar(lattice_per_unit_cell, l) = atom(k, l)		! 'k' will be used for identifying
			end do 							! these element in further last moment
		enddo
		endif

		enddo
	enddo inclusion

	deallocate(atom)

	if (rank.eq.0.and.lattice_per_unit_cell.eq.0) then
		call terminate("Selected ions from 'in.ether' are not present in 'structure.vasp' file")
	end if
	
	! EXPANDING INTO SUPERCELL
	allocate(ion(0:total_info, product(sc)*lattice_per_unit_cell))
	s_count = 0; ion = 0

	! Simulation box start from_ till to_
	fromx = 1; tox = sc(1)
	fromy = 1; toy = sc(2)
	fromz = 1; toz = sc(3)

	if(allocated(stgg_ion)) deallocate(stgg_ion)
	allocate(stgg_ion(product(sc)*lattice_per_unit_cell))
	stgg_ion = 1.0_dp
	do k = fromz, toz
		do j = fromy, toy
			do i = fromx, tox
				do l = 1, lattice_per_unit_cell
			
		s_count = s_count +1				! Counting total no. of ions in supercell
		ion(0, s_count) = s_count			! ID
		ion(1:5, s_count) = ar(l, 1:5)			! Sx, Sy, Sz, species no. & phi
		ion(6:8, s_count) = abc(1, 1:3)*(i - 1) &	! co-ordinates
					+ abc(2, 1:3)*(j - 1) + abc(3, 1:3)*(k - 1) &
					+ ar(l, 6:8)

		if(stg_usl) stgg_ion(s_count) = l

				end do
			end do
		end do
	end do

	deallocate(ar)

	! total no. of lattice points
	total_ions = s_count	! in super cell

	! Staggered using sub-lattices
	if(stg_usl) then
		if(allocated(susl)) deallocate(susl)
		allocate(susl(3, lattice_per_unit_cell))
	end if

	! STAGGERED INFO
	if(staggered) call get_staggered_info(total_ions)

	allocate(tions(0:nspecies))
	tions = 0	! total ions in simulation box w.r.t. species
	do i = 1, total_ions

		tions(int(ion(4, i))) = tions(int(ion(4, i))) + 1

	end do

	if (ovrr.and.XYZ.and..not.Zeeman.and..not.SIA) ovrr_steps = nint(total_ions*ovrr_para)
	if (root) then
		write(6, *) '==> Supercells are generated'
		write(6,*) ''
		write(6, *) '    Total magnetic ions for Monte Carlo operations:', total_ions
		write(6,*) ''
		if (ovrr.and.XYZ.and..not.Zeeman.and..not.SIA) &
                        write(6, "(' ==> Total number of OVRR steps: ',I6)") ovrr_steps
		if (ovrr.and.XYZ.and..not.Zeeman.and..not.SIA) then
			write(6,*) ''
			write(6, "('	MCS steps after which OVRR will be performed: ',I4)") ovrr_MCS
			write(6,*) ''
		end if
	end if
	end subroutine generate_supercell

