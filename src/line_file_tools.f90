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
	! Shared by write_rarrays and write_carrays. A file written by them looks like
	!
	!   [ header ]  magic number, maximum number of lines
	!   [ index  ]  for every line: start position, capacity, size of the data
	!   [ data   ]  the arrays, one after another
	!
	! so line 'at' can hold an array of any length, and can be reached directly.

	! line_file_open: open 'filename' as a stream file. In write mode a missing
	! file is created with an empty index. ios /= 0 if it cannot be opened or
	! is not a file of this kind.

	subroutine line_file_open(mode, filename, u, ios, msg)
	use, intrinsic :: iso_fortran_env, only: int64

	implicit none
	character(len=*), intent(in) :: mode ! 'w' = write, 'r' = read
	character(len=*), intent(in) :: filename
	integer, intent(out) :: u, ios
	character(len=*), intent(out) :: msg

	! change maxlines to allow more lines in NEW files
	integer(int64), parameter :: magic = 7777001_int64, maxlines = 1000_int64
	integer(int64) :: m
	logical :: exists

	u = -1
	msg = ''
	inquire(file=filename, exist=exists)

	if (mode == 'w' .or. mode == 'W') then
		open(newunit=u, file=filename, access='stream', form='unformatted', &
		status='unknown', action='readwrite', iostat=ios, iomsg=msg)
		if (ios /= 0) return
		if (.not. exists) then
			write(u, pos=1, iostat=ios, iomsg=msg) magic, maxlines, &
			spread(0_int64, 1, int(3*maxlines))
			if (ios /= 0) then
				close(u)
				return
			end if
		end if
	else
		open(newunit=u, file=filename, access='stream', form='unformatted', &
		status='old', action='read', iostat=ios, iomsg=msg)
		if (ios /= 0) return
	end if

	read(u, pos=1, iostat=ios, iomsg=msg) m
	if (ios == 0 .and. m /= magic) then
		ios = -99
		msg = 'not a line-indexed file'
	end if
	if (ios /= 0) close(u)
	end subroutine line_file_open


	! line_file_pos: give the position 'pos' where the data of line 'at' starts.
	! Write mode: reserves space for nunits (in place if it fits, otherwise at
	! the end of the file) and stores the data size nunits in the index.
	! Read mode: checks that line 'at' is written and holds exactly nunits of
	! data (so n, the string length and the real kind must all match).
	! lstat = 0 ok, 1 empty line, 2 stored size /= nunits, 3 'at' beyond index,
	!         4 I/O error on the index

	subroutine line_file_pos(mode, u, at, nunits, pos, lstat)
	use, intrinsic :: iso_fortran_env, only: int64, file_storage_size

	implicit none
	character(len=*), intent(in) :: mode ! 'w' = write, 'r' = read
	integer, intent(in) :: u, at
	integer(int64), intent(in) :: nunits ! size of the data in storage units
	integer(int64), intent(out) :: pos
	integer, intent(out) :: lstat

	integer(int64) :: maxlines, epos, offset, capacity, size_file, fsize, w8
	integer :: ios

	pos = 0
	lstat = 4
	w8 = storage_size(0_int64) / file_storage_size

	read(u, pos=1+w8, iostat=ios) maxlines
	if (ios /= 0) return
	if (at > maxlines) then
		lstat = 3
		return
	end if

	! index entry of line 'at'
	epos = 1 + (2 + 3*int(at-1, int64)) * w8
	read(u, pos=epos, iostat=ios) offset, capacity, size_file
	if (ios /= 0) return

	if (mode == 'w' .or. mode == 'W') then
		if (offset == 0 .or. capacity < nunits) then
			inquire(unit=u, size=fsize)
			offset = fsize + 1
			capacity = nunits
		end if
		write(u, pos=epos, iostat=ios) offset, capacity, nunits
		if (ios /= 0) return
	else
		if (offset == 0) then
			lstat = 1
			return
		end if
		if (size_file /= nunits) then
			lstat = 2
			return
		end if
	end if

	pos = offset
	lstat = 0
	end subroutine line_file_pos
