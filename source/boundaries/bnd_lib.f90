!===============================================================================
module bnd_lib
! Boundary Condition Library
!
! Contains the following routines
!  Boundary Strings:
!    read_bndstr - Reads a cellstring from an ASCII or XMDF file,
!                  alllocates and initializes and cell id array
!  Input Formats:
!    read_fluxdata - Reads the boundary flux data from the appropriate file
!    read_snglwsedata - Reads a single water level curve from the from the appropriate file
!    read_multiwsedata - Reads multiple water level curves from the appropriate file
!    read_multiwseh5   -  Reads the multiple water curve data from an XMDF file
!    read_multiveldata - Reads multiple current velocity curves from the appropriate file
!    read_multivelh5 - Reads multiple current velocity curves from an XMDF file
!
! written by Alex Sanchez, USACE-CHL
!===============================================================================
#include "CMS_cpp.h"
   implicit none

contains

!******************************************************************************************
   subroutine read_bndstr(bidfile, bidpath, iBndStrType, idbnd, nstrcells, icells, kfaces)
! Reads a cellstring from an ASCII or XMDF file,
! alllocates and initializes and cell id array
! written by Alex Sanchez, USACE-CHL
!******************************************************************************************
#include "CMS_cpp.h"
      use diag_lib, only: diag_print_error
      use diag_def, only: msg, msg2

      implicit none
      !Input/Output
      character(len=*), intent(in) :: bidfile              !Boundary ID file
      character(len=*), intent(in) :: bidpath              !Boundary ID path
      integer,          intent(in) :: iBndStrType          !Boundary string type, 1-cellstring, 2-nodestring
      integer,          intent(inout) :: idbnd             !Boundary ID number (for *.2dm and *.bid files)
      integer,          intent(out):: nstrcells            !Number of cells in boundary string
      integer,          intent(inout), pointer:: icells(:) !Boundary cells
      integer,          intent(inout), pointer:: kfaces(:) !Boundary faces
      !Internal Variables
      integer :: nstrnodes
      character*10 :: aext
      integer, pointer :: jnodes(:)

      call fileext(bidfile, aext)
      select case (aext)
      case ('h5')
         !Only cellstrings stored in h5 file
         if (iBndStrType == 2) then
            call diag_print_error('Only cellstrings allowed in *.h5 files')
         end if
#ifdef XMDF_IO
         call read_cellstr_h5(bidfile, bidpath, nstrcells, icells)
#endif
      case ('bid')
         if (idbnd == 0) read (bidpath, *) idbnd
         if (iBndStrType == 1) then
            call bnd_read_str_bid(bidfile, idbnd, nstrcells, icells)
         else
            call bnd_read_str_bid(bidfile, idbnd, nstrnodes, jnodes)
         end if
      case ('2dm')
         !Only nodestrings stored in m2d file
         if (iBndStrType == 1) then
            call diag_print_error('Only nodestrings allowed in *.2dm files')
         end if
         if (idbnd == 0) read (bidpath, *) idbnd
         call bnd_read_nodestr_2dm(idbnd, nstrnodes, jnodes)
      end select

      if (nstrcells == 0) then
         msg = 'No cells found for cellstring: '//trim(bidpath)
         msg2 = 'Please check boundary setup and restart'
         call diag_print_error(msg, msg2)
      end if

      if (iBndStrType == 1) then
         !Map id's from full to active grid
         call map_cell_full2active(nstrcells, icells)
         !Check cell string corners and repeat boundary cells if necessary
         call cellstr_bnd(nstrcells, icells, kfaces)
      elseif (iBndStrType == 2) then
         !Convert nodestring to cellstring and determine cell faces
         call nodestr_bnd(nstrnodes, jnodes, nstrcells, icells, kfaces)
      else
         call diag_print_error('Invalid boundary string type')
      end if

      return
   end subroutine read_bndstr

#ifdef XMDF_IO
!*****************************************************************************
   subroutine read_cellstr_h5(bidfile, bidpath, nstrcells, icells)
!*****************************************************************************
      use size_def,  only: ncells
      use diag_lib,  only: diag_print_error
      use diag_def,  only: msg, msg2, msg3
      use const_def, only: READONLY
      use tool_def,  only: xmdf_error
      use xmdf

      implicit none
      !Input/Output
      character(len=*), intent(in)  :: bidfile, bidpath
      integer,          intent(out) :: nstrcells
      integer,          intent(inout), pointer :: icells(:)
      !Internal variables
      integer(XID) :: pid, gid
      integer :: ierr

      call XF_OPEN_FILE(bidfile, READONLY, pid, ierr)
      if (ierr < 0) then
        msg = "Could not open XMDF Boundary ID File: '" // trim(bidfile) // "'"
        msg2 = " - XMDF Error: '" // trim(xmdf_error(ierr)) // "'"
        msg3 = " - Check the input and rerun"
        call diag_print_error(msg, msg2, msg3)
      end if
      call XF_OPEN_GROUP(pid, bidpath, gid, ierr)
      if (ierr < 0) then
        msg = "Incorrect Boundary ID Path: '" // trim(bidpath) // "' from file: '" // trim(bidfile) // "'"
        msg2 = " - XMDF Error: '" // trim(xmdf_error(ierr)) // "'"
        msg3 = " - Check the input and rerun"
        call diag_print_error(msg, msg2, msg3)
      end if
      call XF_GET_PROPERTY_NUMBER(gid, 'Cells', nstrcells, ierr)

      allocate (icells(nstrcells))
      call XF_READ_PROPERTY_INT(gid, 'Cells', nstrcells, icells(1), ierr)
      call XF_CLOSE_GROUP(gid, ierr)
      call XF_CLOSE_FILE(pid, ierr)

      return
   end subroutine read_cellstr_h5
#endif

!*****************************************************************************
   subroutine bnd_read_str_bid(bidfile, idbnd, nstrelem, ielem)
! Reads a boundary string ID information from a Boundary ID file (*.bid)
! The string in the BID file may be a cellstring or a nodestring
! written by Alex Sanchez, USACE-CHL
!*****************************************************************************
      use diag_lib, only: diag_print_error

      implicit none
      !Input/Output
      character(len=*), intent(in)  :: bidfile !Boundary ID file
      integer, intent(in)  :: idbnd    !Boundary ID within bidFile
      integer, intent(out) :: nstrelem !# of boundary string elements (cells or nodes)
      integer, intent(inout), pointer :: ielem(:) !Boundary string element (cell or node) ID's
      !Internal Variables
      integer :: i, k, nbndstr, idum
      logical :: foundfile

      inquire (file=bidfile, exist=foundfile)
      if (.not. foundfile) then
         call diag_print_error('Could not find the Boundary ID file: ', bidfile)
      end if
      open (38, file=bidfile, status='old')
      read (38, *) nbndstr       !# of boundary strings
      if (idbnd > nbndstr) then                                   !Removed this check because each type of boundary has it's own BID file now.  MEB 02/21/2018
         call diag_print_error('Boundary ID number is larger than the number of strings in the Boundary ID File: ', bidfile)
      end if
      do k = 1, nbndstr
         read (38, *) nstrelem
         if (k /= idbnd) then                                      !No need to skip elements at present time.  MEB 02/21/2018
            read (38, *) (idum, i=1, nstrelem) !Skip elements
         else
            allocate (ielem(nstrelem))
            read (38, *) (ielem(i), i=1, nstrelem)
            close (38)
            return
         end if
      end do
      call diag_print_error('Could not read Boundary ID File: ', bidfile)

      return
   end subroutine bnd_read_str_bid

!*****************************************************************************
   subroutine bnd_read_nodestr_2dm(idbnd, nstrnodes, jnodes)
! Extracts the boundary cellstring from the bc_str variable.
!
! Because the node strings are saved at the end of the file in a weird format
! it is easier to read them once, store them, and then reference them later
!
! Note: Not all of the nodes strings in the 2dm file are necessarily forcing
! strings and they may not be necessarilly all of the strings either.
!
! written by Alex Sanchez, USACE-CHL
!*****************************************************************************
      use bnd_def, only: bc_str, nbcstr
      use diag_lib, only: diag_print_error
      use prec_def, only: ikind

      implicit none
      !Input/Output
      integer, intent(in)  :: idbnd
      integer, intent(out) :: nstrnodes
      integer, intent(inout), pointer :: jnodes(:)

      !Initialize
      if (idbnd > nbcstr) then
         call diag_print_error('Boundary ID does not exist')
      end if
      nstrnodes = bc_str(idbnd)%nnodes
      !if(allocated(jnodes)) deallocate(jnodes)
      allocate (jnodes(nstrnodes))
      jnodes = bc_str(idbnd)%nodes

      return
   end subroutine bnd_read_nodestr_2dm

!*************************************************************
   subroutine cellstr_bnd(nstrcells, icells, kfaces)
! Determines the cellstring boundary faces and if necessary
! repeats corner cells to account for multiple boundary faces.
! Only used for Cartesian grids. Boundaries for unstructured
! grids are specified using node strings which avoids confusion
! in determining the boundary faces.
!
! Change Log:
!  Bug fix (Alex Sanchez 5/17/14):  Corrected problem with
!    telescoping refinement at cell second and second to
!    last cells.
!
! Author: Alex Sanchez, USACE-CHL
!*************************************************************
      use size_def, only: ncells, ncellsD
      use geo_def, only: ncface, cell2cell, idirface
      use diag_lib, only: diag_print_error
      use bnd_def, only: nbndcorner, bndcorner

      implicit none
      !Input/Output
      integer, intent(inout)         :: nstrcells
      integer, intent(inout), pointer :: icells(:)
      integer, intent(inout), pointer :: kfaces(:)
      !Internal Variables
      integer :: i, j, k, id1, id2, id, kk
      integer :: nbndtemp, ibndtemp(ncellsD), kfacetemp(ncellsD)

      nbndtemp = 0    !Counter for cell-string, cells may be repeated if at corners

      !Use second cell in string to determine outward face of first cell in string
      id1 = icells(1)
      id2 = icells(2)
      do k = 1, ncface(id2) !Determine the outward face (boundary)
        if (cell2cell(k, id2) > ncells) then
          nbndtemp = nbndtemp + 1
          ibndtemp(nbndtemp) = id1
          do kk = 1, ncface(id1)
            if (idirface(kk, id1) == idirface(k, id2)) then
              kfacetemp(nbndtemp) = kk
              exit
            end if
          end do
        end if
      end do

      do j = 2, nstrcells - 1   !Wu
        id = icells(j)
        do k = 1, ncface(id) !Determine the outward face (boundary)
          if (cell2cell(k, id) > ncells) then
            nbndtemp = nbndtemp + 1
            ibndtemp(nbndtemp) = id
            kfacetemp(nbndtemp) = k
          end if
        end do !k
      end do !j

      !Use second-to-last cell to determine outward face of last cell in string
      id1 = icells(nstrcells)
      id2 = icells(nstrcells - 1)
      do k = 1, ncface(id2) !Determine the outward face (boundary)
        if (cell2cell(k, id2) > ncells) then
          nbndtemp = nbndtemp + 1
          ibndtemp(nbndtemp) = id1
          do kk = 1, ncface(id1)
            if (idirface(kk, id1) == idirface(k, id2)) then
              kfacetemp(nbndtemp) = kk
              exit
            end if
          end do
        end if
      end do !k-face

      if (nbndtemp == 0) then
         !there is an error in the cellstring specification somewhere
         call diag_print_error('Cellstring has no cells at boundary edge')
      end if

      !Note: The variable 'bndcorner' is never used except here.  Do we even need all the extra code here for it?
      if (nstrcells /= nbndtemp) then
        nbndcorner = nbndtemp - nstrcells
        if (allocated(bndcorner)) deallocate (bndcorner)    !meb 03/06/2019  If another WSE cellstring has a corner, you have to deallocate first.
        allocate (bndcorner(nbndcorner))

        deallocate (icells)
        nstrcells = nbndtemp
        allocate (icells(nstrcells))
        icells(1:nstrcells) = ibndtemp(1:nstrcells)
        j = 1
        do i = 2, nstrcells
          if (icells(i - 1) == icells(i)) then
            bndcorner(j) = icells(i)
            j = j + 1
          end if
        end do
      end if
      allocate (kfaces(nstrcells))
      kfaces(1:nstrcells) = kfacetemp(1:nstrcells)

      return
   end subroutine cellstr_bnd

!*************************************************************
   subroutine cellstr_bnd_old(nstrcells, icells, kfaces)
!*************************************************************
      use size_def, only: ncells, ncellsD
      use geo_def, only: ncface, cell2cell
      implicit none

      !Input/Output
      integer, intent(inout)         :: nstrcells
      integer, intent(inout), pointer :: icells(:)
      integer, intent(inout), pointer :: kfaces(:)
      !Internal Variables
      integer :: j, k, id1, id2, id
      integer :: nbndtemp, ibndtemp(ncellsD), kfacetemp(ncellsD)

      nbndtemp = 0    !Counter for cell-string, cells may be repeated if at corners

      !Use second cell in string to determine outward face of first cell in string
      id1 = icells(1)
      id2 = icells(2)
      do k = 1, ncface(id2) !Determine the outward face (boundary)
        if (cell2cell(k, id2) > ncells) then
          nbndtemp = nbndtemp + 1
          ibndtemp(nbndtemp) = id1
          kfacetemp(nbndtemp) = k
        end if
      end do

      do j = 2, nstrcells - 1   !   !Wu
        id = icells(j)
        do k = 1, ncface(id) !Determine the outward face (boundary)
          if (cell2cell(k, id) > ncells) then
            nbndtemp = nbndtemp + 1
            ibndtemp(nbndtemp) = id
            kfacetemp(nbndtemp) = k
          end if
        end do !k
      end do !j

      !Use second-to-last cell to determine outward face of last cell in string
      id1 = icells(nstrcells)
      id2 = icells(nstrcells - 1)
      do k = 1, ncface(id2) !Determine the outward face (boundary)
        if (cell2cell(k, id2) > ncells) then
          nbndtemp = nbndtemp + 1
          ibndtemp(nbndtemp) = id1
          kfacetemp(nbndtemp) = k
        end if
      end do !k-face

      if (nstrcells /= nbndtemp) then
        deallocate (icells)
        nstrcells = nbndtemp
        allocate (icells(nstrcells))
        icells(1:nstrcells) = ibndtemp(1:nstrcells)
      end if
      allocate (kfaces(nstrcells))
      kfaces(1:nstrcells) = kfacetemp(1:nstrcells)

      return
   end subroutine cellstr_bnd_old

!*****************************************************************************
   subroutine nodestr_bnd(nstrnodes, jnodes, nstrcells, icells, kfaces)
! Determine boundary cells and faces from node strings
! written by Alex Sanchez, USACE-CHL
!*****************************************************************************
      use size_def, only: ncells
      use geo_def, only: nncell, node2cell, ncface, cell2node
      use bnd_def, only: bc_str, nbcstr
      use prec_def, only: ikind
      implicit none

      !Input/Output
      integer, intent(in) :: nstrnodes           !Number of nodes on boundary string
      integer, intent(in) :: jnodes(nstrnodes)   !Node ID's on boundary string
      integer, intent(out):: nstrcells           !Number of cells on boundary string
      integer, intent(inout), pointer:: icells(:) !Boundary cells
      integer, intent(inout), pointer:: kfaces(:) !Boundary faces
      !Internal variables
      integer :: ii, j, k, jj, jj2, nd1, nd2

      nstrcells = nstrnodes - 1
      allocate (icells(nstrcells), kfaces(nstrcells))

      icells = 0
      do j = 1, nstrnodes - 1
        nd1 = jnodes(j)
        nd2 = jnodes(j + 1)

        !Search neighboring cells for one connected to nd1 and nd2
        dok: do k = 1, nncell(nd1)
          ii = node2cell(k, nd1)
          if (ii > ncells) cycle
          do jj = 1, ncface(ii)
            if (jj == ncface(ii)) then
              jj2 = 1
            else
              jj2 = jj + 1
            end if
            if ((cell2node(jj, ii) == nd1 .and. cell2node(jj2, ii) == nd2) .or. &
                (cell2node(jj, ii) == nd2 .and. cell2node(jj2, ii) == nd1)) then
              icells(j) = ii
              kfaces(j) = jj
              exit dok
            end if
          end do   !jj neighboring node
        end do dok !k neighboring cell

      end do       !j node pair

      return
   end subroutine nodestr_bnd

!*************************************************************************
   subroutine read_fluxdata(datfile, datpath, ntimes, times, fluxes)
! Reads the boundary flux data from the appropriate file
! written by Alex Sanchez, USACE-CHL
!*****************************************************************************
#include "CMS_cpp.h"
      use prec_def, only: ikind
      use diag_lib, only: diag_print_error
      use comvarbl, only: tjulday0
      use in_lib, only: read_xys, read_tsd

#ifdef XMDF_IO
      use in_xmdf_lib, only: read_dataseth5
#endif
      implicit none

      !Input/Output
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: fluxes(:)
      character(len=*), intent(in) :: datfile, datpath
      !Internal variables
      character(len=10) :: aext
      character(len=200) :: aname, atype
      integer :: ndat
      real(ikind) :: tjuldaybegflux
      real(ikind), pointer :: dat(:, :)

      call fileext(datfile, aext)
      call lowercase(aext)  !fileext doesn't normalize case, and the extension checks below are
                             !lowercase-only literals - without this, a file with an uppercase or
                             !mixed-case extension (e.g. "boundary.XYS") would match none of the
                             !branches below, leaving ntimes (intent(out)) undefined and times/wse
                             !as dangling pointers - confirmed cause of a floating-invalid crash in
                             !plagr_fit much later, far removed from this actual root cause.  MEB 2026
      if (aext(1:2) == 'h5') then
#ifdef XMDF_IO
         call read_dataseth5(datfile, datpath, 'Times', ntimes, times)
         call read_dataseth5(datfile, datpath, 'Flow', ndat, fluxes)
         !ntimes gets overwritten by each read_dataseth5 call (intent(out)) - if the Times and
         !Flow datasets have different lengths, ntimes would silently end up describing Flow's
         !length while the times array itself is only as long as the Times dataset - plagr_fit
         !would then read past the end of times().  MEB 2026
         if (ndat /= ntimes) then
            call diag_print_error('Flux curve Times and Flow datasets have different lengths', &
                                  '  File: '//trim(datfile)//', Path: '//trim(datpath))
         end if
#else
         call diag_print_error('Cannot read flux time series from *.h5 file without XMDF libraries')
#endif
      elseif (aext(1:3) == 'xys') then
         call read_xys(datfile, ntimes, times, fluxes)
      elseif (aext(1:3) == 'tsd') then
         call read_tsd(datfile, aname, atype, ndat, ntimes, tjuldaybegflux, times, dat)
         allocate (fluxes(ntimes))
         fluxes(:) = dat(:, 1)
         deallocate (dat)
         times = times/3600.0 + 24.0*(tjuldaybegflux - tjulday0) !Note conversion to hours
      else
         call diag_print_error('Unrecognized flux time series file extension: '//trim(aext)// &
                                ' (expected .h5, .xys, or .tsd) for file: '//trim(datfile))
      end if

      return
   end subroutine read_fluxdata

!*****************************************************************************
   subroutine read_offsetwsedata(datfile, datpath, ntimes, times, wseoffset)
! Reads a wse offset curve
! written by Honghai Li, USACE-CHL (01/19/17)
!*****************************************************************************
#include "CMS_cpp.h"
      use in_lib, only: read_xys, read_tsd
      use comvarbl, only: tjulday0
      use diag_lib, only: diag_print_error
      use prec_def, only: ikind
#ifdef XMDF_IO
      use in_xmdf_lib, only: read_dataseth5
#endif

      implicit none
      !Input/Output
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: wseoffset(:)
      character(len=*), intent(in) :: datfile, datpath
      !Internal Variables
      integer :: ndat
      character(len=10) :: aext
      character(len=100) :: aname, atype
      real(ikind) :: tjuldaybegwse
      real(ikind), pointer :: dat(:, :)

      call fileext(datfile, aext)
      call lowercase(aext)  !fileext doesn't normalize case, and the extension checks below are
                             !lowercase-only literals - without this, a file with an uppercase or
                             !mixed-case extension (e.g. "boundary.XYS") would match none of the
                             !branches below, leaving ntimes (intent(out)) undefined and times/wse
                             !as dangling pointers - confirmed cause of a floating-invalid crash in
                             !plagr_fit much later, far removed from this actual root cause.  MEB 2026
      if (aext(1:2) == 'h5') then
#ifdef XMDF_IO
         call read_dataseth5(datfile, datpath, 'Offset_Times', ntimes, times)
         call read_dataseth5(datfile, datpath, 'Offset', ndat, wseoffset)
         !ntimes gets overwritten by each read_dataseth5 call (intent(out)) - if the Offset_Times
         !and Offset datasets have different lengths, ntimes would silently end up describing
         !Offset's length while the times array itself is only as long as the Offset_Times
         !dataset - plagr_fit would then read past the end of times().  MEB 2026
         if (ndat /= ntimes) then
            call diag_print_error('Wse offset curve Offset_Times and Offset datasets have different lengths', &
                                  '  File: '//trim(datfile)//', Path: '//trim(datpath))
         end if
#else
         call diag_print_error('Cannot read wse offset time series from *.h5 file without XMDF libraries')
#endif
      elseif (aext(1:3) == 'xys') then
         call read_xys(datfile, ntimes, times, wseoffset)
      elseif (aext(1:3) == 'tsd') then
         call read_tsd(datfile, aname, atype, ndat, ntimes, tjuldaybegwse, times, dat)
         allocate (wseoffset(ntimes))
         wseoffset = dat(:, 1)
         deallocate (dat)
         times = times/3600.0 + 24.0*(tjuldaybegwse - tjulday0) !Note conversions to hours
      else
         call diag_print_error('Unrecognized wse offset time series file extension: '//trim(aext)// &
                                ' (expected .h5, .xys, or .tsd) for file: '//trim(datfile))
      end if

      return
   end subroutine read_offsetwsedata

!*****************************************************************************
   subroutine read_snglwsedata(datfile, datpath, ntimes, times, wse)
! Reads a single water level boundary condition
! written by Alex Sanchez, USACE-CHL
!*****************************************************************************
#include "CMS_cpp.h"
      use in_lib, only: read_xys, read_tsd
      use comvarbl, only: tjulday0
      use diag_lib, only: diag_print_error
      use prec_def, only: ikind
#ifdef XMDF_IO
      use in_xmdf_lib, only: read_dataseth5
#endif
      implicit none

      !Input/Output
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: wse(:)
      character(len=*), intent(in) :: datfile, datpath

      !Internal Variables
      integer :: ndat
      character(len=10) :: aext
      character(len=100) :: aname, atype
      real(ikind) :: tjuldaybegwse
      real(ikind), pointer :: dat(:, :)

      call fileext(datfile, aext)
      call lowercase(aext)  !fileext doesn't normalize case, and the extension checks below are
                             !lowercase-only literals - without this, a file with an uppercase or
                             !mixed-case extension (e.g. "boundary.XYS") would match none of the
                             !branches below, leaving ntimes (intent(out)) undefined and times/wse
                             !as dangling pointers - confirmed cause of a floating-invalid crash in
                             !plagr_fit much later, far removed from this actual root cause.  MEB 2026
      if (aext(1:2) == 'h5') then
#ifdef XMDF_IO
         call read_dataseth5(datfile, datpath, 'Times', ntimes, times)
         call read_dataseth5(datfile, datpath, 'WaterLevel', ndat, wse)
         !ntimes gets overwritten by each read_dataseth5 call (intent(out)) - if the Times and
         !WaterLevel datasets have different lengths (e.g. an out-of-sync edit to the boundary
         !curve), ntimes would silently end up describing WaterLevel's length while the times
         !array itself is only as long as the Times dataset - plagr_fit would then read past the
         !end of times(). Catch the mismatch here instead.  MEB 2026
         if (ndat /= ntimes) then
            call diag_print_error('Water level curve Times and WaterLevel datasets have different lengths', &
                                  '  File: '//trim(datfile)//', Path: '//trim(datpath))
         end if
#else
         call diag_print_error('Cannot read single wse time series from *.h5 file without XMDF libraries')
#endif
      elseif (aext(1:3) == 'xys') then
         call read_xys(datfile, ntimes, times, wse)
      elseif (aext(1:3) == 'tsd') then
         call read_tsd(datfile, aname, atype, ndat, ntimes, tjuldaybegwse, times, dat)
         allocate (wse(ntimes))
         wse = dat(:, 1)
         deallocate (dat)
         times = times/3600.0 + 24.0*(tjuldaybegwse - tjulday0) !Note conversions to hours
      else
         call diag_print_error('Unrecognized single water level file extension: '//trim(aext)// &
                                ' (expected .h5, .xys, or .tsd) for file: '//trim(datfile))
      end if

      return
   end subroutine read_snglwsedata

!***************************************************************************************
   subroutine read_multiwsedata(datfile, datpath, nstrcells, icells, ntimes, times, wsedata)
! Reads a multiple wse boundary condition data from an input file
! written by Alex Sanchez, USACE-CHL
!***************************************************************************************
#include "CMS_cpp.h"
      use diag_lib, only: diag_print_error
      use comvarbl, only: tjulday0
      use in_lib, only: read_tsd
      use prec_def, only: ikind
      implicit none

      !Input/Output
      integer, intent(in):: nstrcells
      integer, intent(inout), pointer:: icells(:)
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: wsedata(:, :)

      !Internal Variables
      integer :: ndat
      real(ikind) :: tjuldaybegwse
      character(len=*), intent(in) :: datfile, datpath
      character(len=100) :: aname, atype
      character(len=10) :: aext

      call fileext(datfile, aext)
      call lowercase(aext)  !fileext doesn't normalize case, and the extension checks below are
                             !lowercase-only literals - without this, a file with an uppercase or
                             !mixed-case extension (e.g. "boundary.XYS") would match none of the
                             !branches below, leaving ntimes (intent(out)) undefined and times/wse
                             !as dangling pointers - confirmed cause of a floating-invalid crash in
                             !plagr_fit much later, far removed from this actual root cause.  MEB 2026
      if (aext(1:2) == 'h5') then
#ifdef XMDF_IO
         call read_multiwseh5(datfile, datpath, nstrcells, icells, ntimes, times, wsedata)
#else
         call diag_print_error('Cannot read muliple wse ', &
                               '  time series from an *.h5 file without XMDF libraries')
#endif
      elseif (aext(1:3) == 'tsd') then
         call read_tsd(datfile, aname, atype, ndat, ntimes, tjuldaybegwse, times, wsedata)
         if (nstrcells /= ndat) then
            call diag_print_error('Problem reading multiple wse data', &
                                  '  Number of time-series curves must be equal to the number of boundary cells')
         end if
         times = times/3600.0 + 24.0*(tjuldaybegwse - tjulday0) !Note conversions to hours
      else
         call diag_print_error('Unrecognized multiple water level file extension: '//trim(aext)// &
                                ' (expected .h5 or .tsd) for file: '//trim(datfile))
      end if

      return
   end subroutine read_multiwsedata

!********************************************************************************************
   subroutine read_multiveldata(datfile, datpath, nstrcells, icells, ntimes, times, udata, vdata)
! Reads a multiple current velocity boundary condition data from an input file
! written by Alex Sanchez, USACE-CHL
!********************************************************************************************
#include "CMS_cpp.h"
      use diag_lib, only: diag_print_error
      use comvarbl, only: tjulday0
      use in_lib, only: read_tsd
      use prec_def, only: ikind
      implicit none

      !Input/Output
      integer, intent(in):: nstrcells
      integer, intent(inout), pointer:: icells(:)
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: udata(:, :), vdata(:, :) !(time,cell)
      character(len=*), intent(in) :: datfile, datpath

      !Internal Variables
      integer :: i, j, j2, j2m1
      integer :: ndat, ncurves
      real(ikind) :: tjuldaybegvel
      character(len=10) :: aext
      character(len=100) :: aname, atype
      real(ikind), pointer :: veldata(:, :)

      call fileext(datfile, aext)
      call lowercase(aext)  !fileext doesn't normalize case, and the extension checks below are
                             !lowercase-only literals - without this, a file with an uppercase or
                             !mixed-case extension (e.g. "boundary.XYS") would match none of the
                             !branches below, leaving ntimes (intent(out)) undefined and times/wse
                             !as dangling pointers - confirmed cause of a floating-invalid crash in
                             !plagr_fit much later, far removed from this actual root cause.  MEB 2026
      if (aext(1:2) == 'h5') then
#ifdef XMDF_IO
         call read_multivelh5(datfile, datpath, nstrcells, icells, ntimes, times, udata, vdata)
#else
         call diag_print_error('Cannot read muliple velocity ', &
                               '  time series from an *.h5 file without XMDF libraries')
#endif
      elseif (aext(1:3) == 'tsd') then
         call read_tsd(datfile, aname, atype, ndat, ntimes, tjuldaybegvel, times, veldata)
         ncurves = ndat/2
         if (nstrcells /= ncurves) then
            call diag_print_error('Problem reading multiple velocity data', &
                                  '  Number of time-series curves must be equal to the number of boundary cells')
         end if
         allocate (udata(ntimes, nstrcells), vdata(ntimes, nstrcells))
         do i = 1, ntimes
            do j = 1, ncurves
               j2 = j*2
               j2m1 = j2 - 1
               udata(i, j) = veldata(i, j2m1)
               vdata(i, j) = veldata(i, j2)
            end do
         end do
         deallocate (veldata)
         times = times/3600.0 + 24.0*(tjuldaybegvel - tjulday0) !Note conversions to hours
      else
         call diag_print_error('Unrecognized multiple velocity file extension: '//trim(aext)// &
                                ' (expected .h5 or .tsd) for file: '//trim(datfile))
      end if

      return
   end subroutine read_multiveldata

#ifdef XMDF_IO
!**********************************************************************************
   subroutine read_multiwseh5(datfile, datpath, nstrcells, icells, ntimes, times, wsedata)
!**********************************************************************************
      use geo_def, only: mapid
      use xmdf
      use prec_def, only: ikind
      use comvarbl, only: input_ver
      use diag_lib, only: diag_print_error
      use diag_def, only: msg, msg2, msg3
      use tool_def, only: xmdf_error
      use const_def, only: READONLY
      implicit none

      !Input/Output
      integer, intent(in):: nstrcells
      integer, intent(inout), pointer:: icells(:)
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: wsedata(:, :) !(time,cell)
      character(len=*), intent(in) :: datfile, datpath

      !Internal Variables
      character :: astring*50, card*80, time_dset*10
      integer :: j, error
      integer(XID) :: PID, GID, WID
      real(4), allocatable :: ftemp(:) !Should be single precision

      time_dset = 'Times'
      if (input_ver >= 5.0) time_dset = 'WSE_Times'
      call XF_OPEN_FILE(datfile, READONLY, PID, error)
      IF (ERROR.LT.0) THEN
        msg = "Unable to open file: '" // trim(datfile) // "'"
        msg2 = " - XMDF Error: '" // trim(xmdf_error(error)) // "'"
        call diag_print_error (msg, msg2)
      ENDIF
      call XF_OPEN_GROUP(PID, datpath, GID, error)
      IF (ERROR.LT.0) THEN 
        msg = "Unable to open dataset: '" // trim(datpath) // "' from file: '" // trim(datfile) // "'"
        msg3 = " - XMDF Error: '" // trim(xmdf_error(error)) // "'"   !Build message before closing, which overwrites ERROR
        call XF_CLOSE_FILE(PID, ERROR)
        call DIAG_PRINT_ERROR(msg, msg3)
      ENDIF

      call XF_GET_PROPERTY_NUMBER(GID, time_dset, ntimes, error)
      if (error < 0) then
        msg  = "Unable to obtain number of times from file: '" // trim(datfile) // "'"
        msg2 = " - Dataset: '" // TRIM(datpath) // "', Subset: '" // TRIM(time_dset) // "'"
        msg3 = " - XMDF Error: '" // trim(xmdf_error(error)) // "'"
        call XF_CLOSE_GROUP(gid,error)
        call XF_CLOSE_FILE(pid, error)
        call diag_print_error (msg, msg2, msg3)
      endif
      
      allocate (ftemp(ntimes), times(ntimes), wsedata(ntimes, nstrcells))
      call XF_READ_PROPERTY_FLOAT(GID, time_dset, ntimes, ftemp(1), error)
      if (error < 0) then
        msg  = "Unable to get list of times from file: '" // trim(datfile) // "'"
        msg2 = " - Dataset: '" // TRIM(datpath) // "', Subset: '" // TRIM(time_dset) // "'"
        msg3 = " - XMDF Error: '" // trim(xmdf_error(error)) // "'"
        call XF_CLOSE_GROUP(gid,error)
        call XF_CLOSE_FILE(pid, error)
        call diag_print_error (msg, msg2, msg3)
      endif

      times = ftemp
      call XF_OPEN_GROUP(GID, "WSE", WID, error)
      if (error < 0) then
        msg = "Unable to open dataset: 'WSE' from file: '" // trim(datfile) // "'"
        msg3 = " - XMDF Error: '" // trim(xmdf_error(error)) // "'"
        call XF_CLOSE_FILE(pid, error)
        call diag_print_error (msg, msg3)
      endif
      
      do j = 1, nstrcells
         write (unit=astring, fmt='(I0)') mapid(icells(j))
         card = 'WaterLevel_'//trim(astring)
         call XF_READ_PROPERTY_FLOAT(WID, trim(card), ntimes, ftemp(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE values')
         wsedata(:, j) = ftemp(:)
      end do
      call XF_CLOSE_GROUP(GID, error)
      call XF_CLOSE_FILE(PID, error)
      deallocate (ftemp)

      return
   end subroutine read_multiwseh5

!************************************************************************************************
   subroutine read_multivelh5(datfile, datpath, nstrcells, icells, ntimes, times, udata, vdata)
!************************************************************************************************
      use geo_def, only: mapid
      use diag_lib, only: diag_print_error
      use xmdf
      use prec_def, only: ikind
      use comvarbl, only: input_ver
      use const_def, only: READONLY
      implicit none

      !Input/Output
      integer, intent(in):: nstrcells
      integer, intent(inout), pointer:: icells(:)
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: udata(:, :), vdata(:, :)
      character(len=*), intent(in) :: datfile, datpath

      !Internal Variables
      character :: astring*50, card*80, time_dset*10
      integer :: j, error
      integer(XID) :: PID, GID, LID, RID, TID, BID
      real(4), allocatable :: ftemp(:), ftemp2(:) !Should be single precision

      time_dset = 'Times'
      if (input_ver >= 5.0) time_dset = 'Vel_Times'

      call XF_OPEN_FILE(datfile, READONLY, PID, error)
      call XF_OPEN_GROUP(PID, datpath, GID, error)
      call XF_GET_PROPERTY_NUMBER(GID, time_dset, ntimes, error)

      if (error .lt. 0) then   !if Vel_Times does not exist, use WSE_Times
         time_dset = 'WSE_Times'
         call XF_GET_PROPERTY_NUMBER(GID, time_dset, ntimes, error)
         if (error < 0) call diag_print_error("Cannot find times for boundary at: "//trim(datpath)//"/"//trim(time_dset))
      end if

      allocate (times(ntimes), udata(ntimes, nstrcells), vdata(ntimes, nstrcells))
      allocate (ftemp(ntimes), ftemp2(ntimes))
      call XF_READ_PROPERTY_FLOAT(GID, time_dset, ntimes, ftemp(1), error)
      if (error < 0) call diag_print_error("Cannot read times for boundary at: "//trim(datpath)//"/"//trim(time_dset))
      times = ftemp
      call XF_OPEN_GROUP(GID, "Left", LID, error)
      call XF_OPEN_GROUP(GID, "Right", RID, error)
      call XF_OPEN_GROUP(GID, "Top", TID, error)
      call XF_OPEN_GROUP(GID, "Bottom", BID, error)
      do j = 1, nstrcells
         write (unit=astring, fmt='(I0)') mapid(icells(j))
         card = 'Velocity_'//trim(astring)
         call XF_READ_PROPERTY_FLOAT(LID, trim(card), ntimes, ftemp(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Left face')
         udata(:, j) = ftemp(:)

         call XF_READ_PROPERTY_FLOAT(RID, trim(card), ntimes, ftemp(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Right face')

         call XF_READ_PROPERTY_FLOAT(TID, trim(card), ntimes, ftemp2(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Top face')
         vdata(:, j) = ftemp2(:)

         call XF_READ_PROPERTY_FLOAT(BID, trim(card), ntimes, ftemp2(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Bottom face')

         udata(:, j) = 0.5*(ftemp(:) + udata(:, j))      !Average Left and Right faces
         vdata(:, j) = 0.5*(ftemp2(:) + vdata(:, j))     !Average Top and Bottom faces
      end do !j
      call XF_CLOSE_GROUP(LID, error)
      call XF_CLOSE_GROUP(RID, error)
      call XF_CLOSE_GROUP(TID, error)
      call XF_CLOSE_GROUP(BID, error)
      call XF_CLOSE_GROUP(GID, error)
      call XF_CLOSE_FILE(PID, error)
      deallocate (ftemp, ftemp2)

      return
   end subroutine read_multivelh5

!************************************************************************************************
   subroutine read_multiwsevelh5(datfile, datpath, nstrcells, icells, ntimes, times, wsevel)
! Reads multiple water level and velocity data from an XMDF file
! The values are specified at each boundary cell
! written by Alex Sanchez, USACE-CHL
!************************************************************************************************
      use geo_def, only: mapid
      use diag_lib, only: diag_print_error
      use xmdf
      use prec_def, only: ikind
      use comvarbl, only: input_ver
      use const_def, only: READONLY
      implicit none

      !Input/Output
      integer, intent(in):: nstrcells
      integer, intent(inout), pointer:: icells(:)
      integer, intent(out):: ntimes
      real(ikind), intent(inout), pointer:: times(:)
      real(ikind), intent(inout), pointer:: wsevel(:, :, :)
      character(len=*), intent(in) :: datfile, datpath

      !Internal Variables
      character :: astring*50, card*80, time_dset*10
      integer :: j, error
      integer(XID) :: PID, GID, LID, RID, TID, BID, WID
      real(4), allocatable :: ftemp(:), ftemp2(:) !Should be single precision

      time_dset = 'Times'
      if (input_ver >= 5.0) time_dset = 'WSE_Times'

      call XF_OPEN_FILE(datfile, READONLY, PID, error)
      call XF_OPEN_GROUP(PID, datpath, GID, error)
      call XF_GET_PROPERTY_NUMBER(GID, time_dset, ntimes, error)
      if (error < 0) call diag_print_error("Cannot find times for boundary at: "//trim(datpath)//"/"//trim(time_dset))

      allocate (times(ntimes), wsevel(ntimes, nstrcells, 3))
      allocate (ftemp(ntimes), ftemp2(ntimes))
      call XF_READ_PROPERTY_FLOAT(GID, time_dset, ntimes, ftemp(1), error)
      if (error < 0) call diag_print_error("Cannot read times for boundary at: "//trim(datpath)//"/"//trim(time_dset))

      times = ftemp
      call XF_OPEN_GROUP(GID, "Left", LID, error)
      call XF_OPEN_GROUP(GID, "Right", RID, error)
      call XF_OPEN_GROUP(GID, "Top", TID, error)
      call XF_OPEN_GROUP(GID, "Bottom", BID, error)
      call XF_OPEN_GROUP(GID, "WSE", WID, error)
      do j = 1, nstrcells
         write (unit=astring, fmt='(I0)') mapid(icells(j))
         card = 'Velocity_'//trim(astring)
         call XF_READ_PROPERTY_FLOAT(LID, trim(card), ntimes, ftemp(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Left face')
         wsevel(:, j, 1) = ftemp(:)

         call XF_READ_PROPERTY_FLOAT(RID, trim(card), ntimes, ftemp(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Right face')

         call XF_READ_PROPERTY_FLOAT(TID, trim(card), ntimes, ftemp2(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Top face')
         wsevel(:, j, 2) = ftemp2(:)

         call XF_READ_PROPERTY_FLOAT(BID, trim(card), ntimes, ftemp2(1), error)
         if (error < 0) call diag_print_error('Problem reading Multiple WSE-Vel BC - Bottom face')

         wsevel(:, j, 1) = 0.5*(ftemp(:) + wsevel(:, j, 1))   !Average Left and Right faces
         wsevel(:, j, 2) = 0.5*(ftemp2(:) + wsevel(:, j, 2))  !Average Top and Bottom faces

         card = 'WaterLevel_'//trim(astring)
         call XF_READ_PROPERTY_FLOAT(WID, trim(card), ntimes, ftemp(1), error) !WSE
         if (error < 0) call diag_print_error('Problem reading Multiple WSE values')

         wsevel(:, j, 3) = ftemp(:) !WSE
      end do !j
      call XF_CLOSE_GROUP(LID, error)
      call XF_CLOSE_GROUP(RID, error)
      call XF_CLOSE_GROUP(TID, error)
      call XF_CLOSE_GROUP(BID, error)
      call XF_CLOSE_GROUP(WID, error)
      call XF_CLOSE_GROUP(GID, error)
      call XF_CLOSE_FILE(PID, error)
      deallocate (ftemp, ftemp2)

      return
   end subroutine read_multiwsevelh5
#endif

end module bnd_lib
