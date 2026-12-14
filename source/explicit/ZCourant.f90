!***********************************************************************
    module EXP_Courant_def
! Courant numbers and failure limits of the explicit scheme
!***********************************************************************
    use prec_def, only: ikind
    implicit none

    real(ikind), allocatable :: crnow(:)  !Courant number of each cell at the current time step [-]
    real(ikind), allocatable :: crmax(:)  !Largest Courant number of each cell since the last write [-]
    integer :: crsteps = 0                !Time steps accumulated in crmax since the last write
    integer :: ncrwarn = 0                !Number of Courant warnings given so far

    real(ikind), parameter :: crwarn   = 1.0_ikind     !Courant number above which a warning is given [-]
    real(ikind), parameter :: crfail   = 10.0_ikind    !Courant number above which the run is stopped [-]
    real(ikind), parameter :: etafail  = 1000.0_ikind  !Water level magnitude above which the run is stopped [m]
    integer,     parameter :: ncrwarnmax = 5           !Maximum number of Courant warnings

    end module EXP_Courant_def

!***********************************************************************
    subroutine explicit_courant_update()
! Calculates the Courant number of every cell for the current time step,
! keeps the largest value of each cell, and stops the run (after writing
! the diagnostic file) when the solution has clearly failed.
!
! Courant number = dt*(|u|+sqrt(g*h))/dx in x and dt*(|v|+sqrt(g*h))/dy
! in y. The larger of the two is used. Dry cells are given 0.
! Needs the cell-centered velocities of the current time step.
!***********************************************************************
    use EXP_Global_def, only: dt, drydep
    use EXP_Courant_def
    use flow_def, only: eta, u, v, grav
    use geo_def,  only: zb, dx, dy
    use size_def, only: ncells, ncellsD
    use prec_def, only: ikind
    implicit none

    integer :: i
    real(ikind) :: depth, c, crx, cry
    logical :: failed

    if(.not.allocated(crmax))then
      allocate(crnow(ncellsD),crmax(ncellsD))
      crnow = 0.0_ikind
      crmax = 0.0_ikind
    endif

    failed = .false.
!$omp parallel do private(depth,c,crx,cry) reduction(.or.:failed)
    do i=1,ncells
      !Note: the tests are written so that NaN counts as a failure
      if(.not.(abs(eta(i))<etafail))then
        failed = .true.
        cycle
      endif
      depth = eta(i) - zb(i)
      if(depth>drydep)then
        c = sqrt(grav*depth)
        crx = (abs(u(i))+c)*dt/dx(i)
        cry = (abs(v(i))+c)*dt/dy(i)
        if(.not.(crx<crfail .and. cry<crfail))then
          failed = .true.
          cycle
        endif
        crnow(i) = max(crx,cry)
      else
        crnow(i) = 0.0_ikind
      endif
      crmax(i) = max(crmax(i),crnow(i))
    enddo
!$omp end parallel do
    crsteps = crsteps + 1

    if(failed) call explicit_courant_fail()

    return
    end subroutine explicit_courant_update

!***********************************************************************
    subroutine explicit_courant_fail()
! Reports the first cell found that has failed, writes the diagnostic
! file, and stops the run
!***********************************************************************
    use EXP_Global_def, only: dt, drydep
    use EXP_Courant_def
    use flow_def, only: eta, u, v, grav
    use geo_def,  only: zb, dx, dy, xc, yc
    use size_def, only: ncells
    use comvarbl, only: timehrs
    use diag_lib, only: diag_print_error
    use out_def,  only: dgoutfile
    use prec_def, only: ikind
    implicit none

    integer :: i,icell
    real(ikind) :: depth, c, crx, cry
    character(len=200) :: msg1,msg2,msg3,msg4

    icell = 0
    msg1 = ' '
    do i=1,ncells
      if(.not.(abs(eta(i))<etafail))then
        icell = i
        write(msg1,'(A,F0.0,A)') 'The explicit solution has failed: the water level is not finite or exceeds ',etafail,' m'
        exit
      endif
      depth = eta(i) - zb(i)
      if(depth>drydep)then
        c = sqrt(grav*depth)
        crx = (abs(u(i))+c)*dt/dx(i)
        cry = (abs(v(i))+c)*dt/dy(i)
        if(.not.(crx<crfail .and. cry<crfail))then
          icell = i
          write(msg1,'(A,F0.1)') 'The explicit solution has failed: the Courant number is not finite or exceeds ',crfail
          exit
        endif
      endif
    enddo

    call explicit_courant_write(.true.)

    write(msg2,'(A,F0.4,A,I0)') '  Time = ',timehrs,' hrs, first failed cell = ',icell
    if(icell>0)then
      if(allocated(xc) .and. allocated(yc))then
        write(msg3,'(A,F0.1,A,F0.1,A,F0.3,A,F0.3,A,F0.3)') '  Location = (',xc(icell),', ',yc(icell),&
          '), water level = ',eta(icell),', bed = ',zb(icell),', speed = ',sqrt(u(icell)**2+v(icell)**2)
      else
        write(msg3,'(A,F0.3,A,F0.3,A,F0.3)') '  Water level = ',eta(icell),', bed = ',zb(icell),&
          ', speed = ',sqrt(u(icell)**2+v(icell)**2)
      endif
    else
      msg3 = ' '
    endif
    write(msg4,'(A,F0.3,A)') '  Reduce HYDRO_TIMESTEP (currently ',dt,' sec). See Courant_Number_Max in '//trim(dgoutfile)

    call diag_print_error(trim(msg1),trim(msg2),trim(msg3),trim(msg4))

    return
    end subroutine explicit_courant_fail

!***********************************************************************
    subroutine explicit_courant_write(failure)
! Writes the Courant numbers to the diagnostic file (*_diag.h5):
!   Courant_Number_Max - largest value of each cell since the last write
!   Courant_Number     - value at the current time step
! After a failure it also writes the depth, water level and velocity.
! Gives a warning when the largest Courant number is above 1.
! Called at the water level output times, and when the run fails.
!***********************************************************************
#include "CMS_cpp.h"
    use EXP_Courant_def
    use comvarbl, only: timehrs
    use diag_lib, only: diag_print_warning
    use flow_def, only: eta, u, v
    use geo_def,  only: zb, xc, yc
    use out_def,  only: dgoutfile, simlabel
    use out_lib,  only: writescalh5, writevech5
    use size_def, only: ncells, ncellsD
    use prec_def, only: ikind
    implicit none

    logical, intent(in) :: failure
    integer :: nn,imax,nabove
    real(ikind) :: crbig,val(ncellsD)
    character(len=200) :: apath,msg1,msg2,msg3

    if(.not.allocated(crmax)) return
    if(crsteps==0 .and. .not.failure) return

    !Warning (not at a failure, which is reported separately)
    if(.not.failure)then
      crbig = maxval(crmax(1:ncells))
      if(crbig>crwarn .and. ncrwarn<ncrwarnmax)then
        ncrwarn = ncrwarn + 1
        imax = maxloc(crmax(1:ncells),dim=1)
        nabove = count(crmax(1:ncells)>crwarn)
        write(msg1,'(A,F0.2,A,F0.3,A)') 'The explicit Courant number reached ',crbig,' at time = ',timehrs,' hrs'
        write(msg2,'(A,I0,A,F0.1,A,I0)') '  ',nabove,' cells were above ',crwarn,', the largest is cell ',imax
        if(allocated(xc) .and. allocated(yc))then
          write(msg3,'(A,F0.1,A,F0.1,A)') '  Location = (',xc(imax),', ',yc(imax),'). Consider reducing HYDRO_TIMESTEP.'
        else
          msg3 = '  Consider reducing HYDRO_TIMESTEP.'
        endif
        call diag_print_warning(trim(msg1),trim(msg2),trim(msg3),&
          '  The cells are shown in Courant_Number_Max in the diagnostic file (*_diag.h5).')
        if(ncrwarn==ncrwarnmax) call diag_print_warning('Further explicit Courant number warnings will not be shown')
      endif
    endif

#ifdef XMDF_IO
    nn = len_trim(simlabel)
    apath = simlabel(1:nn)//'_diag/'
    call writescalh5(dgoutfile,apath,'Courant_Number_Max',crmax,'none',timehrs,1)
    call writescalh5(dgoutfile,apath,'Courant_Number',crnow,'none',timehrs,1)
    if(failure)then
      val = -zb
      call writescalh5(dgoutfile,apath,'Depth_Debug',val,'m',timehrs,1)
      val = eta - zb
      call writescalh5(dgoutfile,apath,'Total_Depth_Debug',val,'m',timehrs,1)
      call writescalh5(dgoutfile,apath,'Water_Elevation_Debug',eta,'m',timehrs,1)
      call writevech5 (dgoutfile,apath,'Current_Velocity_Debug',u,v,'m/s',timehrs,1)
    endif
#endif

    crmax = crnow
    crsteps = 0

    return
    end subroutine explicit_courant_write
