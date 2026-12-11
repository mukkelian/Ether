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

	subroutine startup(values)

	use init

	implicit none

	integer,dimension(8), intent(in) :: values

	write(6, *) ""
	write(6, *) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"      
	write(6, *) "~~~~~                      ETHER                        ~~~~~"
	write(6, *) "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
	write(6, *) ""
	write(6, '(" PROGRAM STARTED on date ",i2,"-",i2,"-",i4)') values(3),values(2), values(1)
	write(6, "(' at time ',i2,' hrs. ',i2,' min. ',i2,' sec. ')") values(5:7)
	write(6, *)""

	call system('rm -rf data spins')
	call system('mkdir data')
	if(wss) call system('mkdir spins')

	if(Ising) then
		write(6, *) "Based on Ising model"
	elseif(XYZ) then
		write(6, *) "Based on classical XYZ model"
	else
		write(6, *) "WARNING: unable to get right model ID"
		write(6, *) "setting model to default 'XYZ model (ID = XYZ)'"
		model = 'xyz'
		XYZ = .TRUE.
	end if
	
	write(6, *)""
	write(6, *) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
	write(6, *) 'Working on Monte Carlo steps'
	write(6, *) 'per Spin (MCS)'
	write(6, *) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
	write(6, "(1X,A21,I8)") 'Total MCS steps: ', tmcs
	write(6, "(1X,A21,I8)") 'Equilibration steps: ', tmcs_eq
	write(6, *) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
	write(6, *) ''
        write(6, '(I4,1x,I4,1x,I4,"  :: Lx, Ly, Lz <==> Supercell (SC) size")') sc
        write(6, *)''
        write(6, '(2X,A2,3x,A2,3x,A2,2x,"(boundary conditions along x,y, and z-axis, respectively)")') bc(1:3)
        write(6, *)"                    'o' => open; 'c' => closed"
        write(6, *)''
	write(6, *)'==> Spins are set in random configurations'

        if((angle.eqv..FALSE.).and.XYZ) then
        	write(6, *) '==> Spin vectors will be chosen as per George Marsaglia method'
        	write(6, *)''
        	write(6, *) '     >  George Marsaglia, The Annals of Mathematical Statistics'
        	write(6, *) '        Vol. 43, No. 2, 645-646 (1972).'
        	write(6, *)''
        elseif(angle.and..not.Ising) then
        	write(6, '(" ==> +/-",f6.2," deg. angle has been chosen for the convergence")') dphi/convert_to_rad
        	write(6, *)''
        	write(6, *) '     >  Application of the Monte Carlo Method in Statistical Physics'
        	write(6, *) '        by Kurt Binder, Second Edition'
        	write(6, *)''
                end if

	if(Ising) then
		write(6, *) '==> Spin states will be chosen from two states i.e., +S and -S'
	end if
	
        if (ovrr.and.XYZ.and..not.Zeeman.and..not.SIA)then
        	write(6, '(" ==> Overrelaxation (OVRR) method will be applied with OVRR parameter :: ", f7.4)') ovrr_para
        	write(6, *)''
        	write(6, *) '     >  Michael Creutz, Physical Review D Vol. 36, 2 (1987).'
        	write(6, *) '     >  J. L. Alonso and A. Tranacon, Physical Review B Vol. 53, 5 (1996).'
        	write(6, *) '     >  Nicholas Metropolis, Arianna W. Rosenbluth, Marshall N. Rosenblunth,'
        	write(6, *) '        Augusta H. Teller, and Edward Teller, The Journal of Chemical Physics'
        	write(6, *) '        Vol. 21, 1087 (1953).'
                write(6, *) ''
                write(6, *) '       +-----------------------------------------------------------------------+'
       		write(6, *) '       | NOTE: OVRR algo is not compatible for ZEEMAN = .TRUE. and SIA = .TRUE.|'
                write(6, *) '       +-----------------------------------------------------------------------+'
                write(6, *) ''
        else
        	write(6, *) '==> Metropolis algorithm will be used'
        	write(6, *)''
        	write(6, *) '     >  Nicholas Metropolis, Arianna W. Rosenbluth, Marshall N. Rosenblunth,'
        	write(6, *) '        Augusta H. Teller, and Edward Teller, The Journal of Chemical Physics'
        	write(6, *) '        Vol. 21, 1087 (1953).'
        	write(6, *)''
        end if

	if(PTalgo) then
		write(6, *) '==> Parallel Tempering (PT) algo will be used along with Metropolis algorithm'
		write(6, '("     with exchange interval", i4)') exchange_interval
		write(6, *) ''
		write(6, *) '     >  Koji Hukushima and Koji Nemoto, Journal of the Physical Society'
		write(6, *) '	 of Japan 65, 1604-1608 (1996).'
		write(6, *) ''

	!if(temp_ex.eqv..FALSE.)then
	!	write(6, '(" ==> Temperature points will be generated as per the method given in the appendix")')
	!	write(6, *) ''
	!	write(6, *) '     >  Koji Hukushima, Physical Review E 60, 4 (1999).'
	!	write(6, *)''
	!else
		write(6, *) '==> Equi-spaced temperature points have been considered for Exchange algorithm'
	!end if

	end if

	if(Zeeman)then
                if(para)then
                        lbl = ' as H/J'
                else
                        lbl = " in Tesla"
                end if
		write(6, '(" ==> Magnetic field ::", f10.4,1x,f10.4,1x,f10.4, " &
			(Mx, My, Mz)",A9," is SELECTED!")') h, lbl
	end if

	if(SIA)then
                if(para)then
                        lbl = " as SIA/J"
                else
                        lbl = " in meV"
                end if
		write(6, '(" ==> SIA (Single Ion Anisotropy) ", A9," is SELECTED!")') lbl
	end if

	if(para)then
                write(6, *) '==> Calculations in terms of parameters is ON!'
                write(6, '(" ==> Parameters w.r.t. ",f8.3, " meV has been taken")') J_para
	end if
	
	if(ssp.and..not.ISING) then
			write(6, *) '==> Spiral State Parameter is TRUE!'
       		write(6, *) ''
       		write(6, "('     >  sum(Si X Sj) will be calculated along the &
                        direction of [',f4.1,1x,f4.1,1x,f4.1,']')") ss_direc
       		write(6, *) ''
	end if

	if(scaled.and.XYZ)then
		write(6, *) '==> Spins are scaled from S to sqrt(S(S+1))'
	else
		write(6, *) '==> Spins (S) are not scaled'
	end if

	if(trim(adjustl(random_algo))=='mt19937')then
		write(6, *) '==> Random Algo: mt19937'
		write(6, *) '	> Matsumoto, M. and Nishimura, T. (1998). "Mersenne Twister: A'
		write(6, *) '	  623-Dimensionally Equidistributed Uniform Pseudo-Random Number'
		write(6, *) '	  Generator." ACM Transactions on Modeling and Computer Simulation'
		write(6, *) '	  (TOMACS), 8(1), 3-30.'
	else
		write(6, *) '==> Random Algo: xoshiro256'
		write(6, *) '	>  https://gcc.gnu.org/onlinedocs/gfortran/RANDOM_005fNUMBER.html'
	end if

	if(TB2J) write(6, *) '==> Interactions (only J_iso, J_ani, DMI) using TB2J are considered'
	if(.not.wss) write(6, *) '==> Writing spin files at each temperature is SWITCHED OFF'

	if(stg_usl) write(6, *) '==> Staggerd magnetiastion will be calculated using magnetisation from sub-lattices'
	end subroutine startup
