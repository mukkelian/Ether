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

	!Description
	! write_carrays: write/read (mode = 'w'/'r') the character arrays passed as 'val' 
	! of length 'n' in/from the 'filename' on line 'at'

	! Every line can hold an array of any length. The position of each line is
	! kept in an index at the start of the file (see line_file_open, line_file_pos).

	! Here found (output argument) logic tells file is present and line 'at'
	! holds exactly n strings (read), or the array is stored (write)

	! The string length is taken from 'val'; read with the same length as written.

	subroutine write_carrays(mode, filename, n, val, at, found)
	use init, only: root
	use, intrinsic :: iso_fortran_env, only: int64, file_storage_size

	implicit none
	character(len=*), intent(in) :: mode ! 'w' = write, 'r' = read
	character(len=*), intent(in) :: filename
	integer,intent(in) :: n ! number of elements in val
	character(len=*),intent(inout) :: val(n) ! 1-D array of n strings
	integer,intent(in) :: at ! position (line number)

	integer :: u, ios, lstat
	integer(int64) :: pos, nunits
	character(len=256) :: msg

	logical, intent(out) :: found
	found = .False.
	if (n < 1)  error stop 'write_carrays: n must be >= 1'
	if (at < 1) error stop 'write_carrays: "at" must be >= 1'

	select case (mode)
	case ('w', 'W', 'r', 'R')
	case default; error stop 'write_carrays: mode must be "w" or "r"'
	end select

	! size of n strings in file storage units
	nunits = int(n, int64) * (storage_size(val) / file_storage_size)

	! open the file (a new file gets an empty index)
	call line_file_open(mode, filename, u, ios, msg)
	if (ios /= 0) then
		if(root) write(*,'(a)') ' ==> write_carrays: cannot open '//trim(filename)//': '//trim(msg)
		return
	end if

	! position of line 'at' in the file
	call line_file_pos(mode, u, at, nunits, pos, lstat)
	if (lstat /= 0) then
		if(root) then
			select case (lstat)
			case (1); write(*,'(a,i0,a)') ' ==> write_carrays: line ', at, ' of '//trim(filename)//' is empty'
			case (2); write(*,'(a,i0,a,i0,a)') ' ==> write_carrays: line ', at, ' of '//trim(filename)// &
						' does not hold ', n, ' strings of this size'
			case (3); write(*,'(a,i0,a)') ' ==> write_carrays: line ', at, ' is beyond the index of '//trim(filename)
			case default; write(*,'(a)') ' ==> write_carrays: cannot read the index of '//trim(filename)
			end select
		end if
		close(u)
		return
	end if

	if (mode == 'w' .or. mode == 'W') then
		write(u, pos=pos, iostat=ios, iomsg=msg) val
	else
		read (u, pos=pos, iostat=ios, iomsg=msg) val
	end if

	if (ios /= 0) then
		write(*,'(a,i0,a)') 'write_carrays: I/O error at line ', at, ': '//trim(msg)
		close(u)
		error stop
	end if

	found = .True.
	close(u)
	end subroutine write_carrays
