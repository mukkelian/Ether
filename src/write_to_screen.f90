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
! print_lines(filename, n)
!   n = -1 : print all lines
!   n =  0 : print nothing
!   n >  0 : print the first n lines (or fewer if the file is shorter)

	subroutine write_to_screen(filename, n)

	implicit none
	character(len=*), intent(in) :: filename
	integer, intent(in) :: n
	character(len=:), allocatable :: line
	integer :: u, ios, count

	if (n == 0) return                       ! nothing to print
	if (n < -1) then
		write(6,*) '==> write_to_screen: invalid n =', n
		return
	end if

	open(newunit=u, file=filename, status='old', action='read', iostat=ios)
	if (ios /= 0) then
		write(6,*) '==> write_to_screen: cannot open ', trim(filename)
		return
	end if

	write(6,*) ''
	write(6, *) 'FILE: ', trim(filename)
	write(6, *) ''
	count = 0
	do
		if (n > 0 .and. count >= n) exit	! reached the requested number
		call read_line(u, line, ios)
		if (ios /= 0) exit	! end of file
		write(6,*) line
		count = count + 1
	end do
	write(6,*) ''
	close(u)

	contains

	! Reads one complete line of any length
	subroutine read_line(u, line, ios)
		integer, intent(in) :: u
		character(len=:), allocatable, intent(out) :: line
		integer, intent(out) :: ios
		character(len=256) :: buf
		integer :: sz
		line = ''
		do
		read(u, '(a)', advance='no', iostat=ios, size=sz) buf
		line = line // buf(1:sz)
		if (is_iostat_eor(ios)) then
		ios = 0
		return
		end if
		if (ios /= 0) return
		end do
	end subroutine read_line

	end subroutine write_to_screen

