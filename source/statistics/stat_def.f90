!========================================================= 
module stat_def
! Module for Global statistics library
! written by Alex Sanchez, USACE-CHL
!=========================================================
    use prec_def      
    implicit none
    save
    
    !File name
    character(len=200) :: statfile,statpath
    
    !Number of statistics periods already written for each group (-1 = not yet initialized).
    !Used to decide when a statistics period is complete, see stat_period_done.
    integer :: nflowper,nsedper,nsalper,nwaveper

    !Global stats
    logical :: calc_stats
    integer :: nstatcount
    real(ikind) :: tstat(3)
    character(len=200) :: stat_file
    
    !Flow stats
    logical :: flowstats
    integer :: nflowstatcount
    real(ikind) :: tflowstat(3)  !(start time [hrs], end time [hrs], calc interval [hrs])
    real(ikind), allocatable :: uvmax(:),umax(:),vmax(:)       !Maximum currents [m/s]
    real(ikind), allocatable :: tuvmax(:)                      !Time of maximum currents [m/s]
    real(ikind), allocatable :: uvr(:),ur(:),vr(:)             !Residual currents (net) [m/s]
    real(ikind), allocatable :: uvmaxgrad(:)                   !Maximum current gradients [1/s]
    real(ikind), allocatable :: uvcurv(:)                      !Average curvature of velocity field, 1/Rc [1/m]
    real(ikind), allocatable :: etamax(:)                      !Maximum water level (inundation) [m]
    real(ikind), allocatable :: tetamax(:)                     !Time of maximum water level (inundation) [m]
    real(ikind), allocatable :: etamin(:)                      !Minimum water level [m]
    real(ikind), allocatable :: tetamin(:)                     !Time of minimum water level [m]
    real(ikind), allocatable :: etamean(:)                     !Mean water level [m]
    real(ikind), allocatable :: etamaxgrad(:)                  !Maximum water level gradients (-)
    real(ikind), allocatable :: hydper(:)                      !Average hydroperiod (fraction of time wet) (-)
    real(ikind), allocatable :: rspavg(:),rsuavg(:),rsvavg(:)  !Average Normalized Residuals
    real(ikind), allocatable :: rspmax(:),rsumax(:),rsvmax(:)  !Mean Normalized Residuals
    real(ikind), allocatable :: cflxmax(:),cflymax(:)          !Courant numbers CFLx = (abs(u)+sqrt(grav*h))*dtime/dx
    real(ikind), allocatable :: Rexmax(:),Reymax(:)            !Maximum Reynolds numbers Rex = h*Ux/mu
    real(ikind), allocatable :: Frxmax(:),Frymax(:)            !Maximum Froude numbers Frx = Ux/sqrt(grav*h)    
    real(ikind), allocatable :: umaxgradx(:),umaxgrady(:)      !u current gradients [1/s]
    real(ikind), allocatable :: vmaxgradx(:),vmaxgrady(:)      !v current gradients [1/s]
    real(ikind), allocatable :: umaxcurvx(:),umaxcurvy(:)      !u current curvature [1/s/m]
    real(ikind), allocatable :: vmaxcurvx(:),vmaxcurvy(:)      !v current curvature [1/s/m]
    
    !Grid quality (calculated inide flow stats)
    real(ikind), allocatable :: qhgradxmax(:),qhgradymax(:)    !Grid quality indicators based on depth slopes
    real(ikind), allocatable :: qhcurvxmax(:),qhcurvymax(:)    !Grid quality indicators based on depth curvatures
    real(ikind), allocatable :: qcelmax(:)                     !Grid quality indicator based on wave length
    real(ikind), allocatable :: qcflxmax(:),qcflymax(:)        !Grid quality indicator based on Courant numbers      
    real(ikind), allocatable :: qFrxmax(:),qFrymax(:)          !Grid quality indicator based on Courant numbers      
    real(ikind), allocatable :: qareachg(:)                    !Grid smoothness (static)
    
    !Sediment Stats
    logical :: sedstats
    integer :: nsedstatcount
    real(ikind) :: tsedstat(3)  !(start time [hrs], end time [hrs], calc interval [hrs])
    real(ikind), allocatable :: qtxmax(:),qtymax(:),qtmax(:) !Maximum transpor rate [kg/m/s]
    real(ikind), allocatable :: qtxn(:),qtyn(:),qtn(:)       !Net transport rate [kg/m/s]
    real(ikind), allocatable :: qtg(:)                       !Gross transport rate [kg/m/s]   
    real(ikind), allocatable :: rsCtm(:)                     !Mean of Normalized Residuals
    
    !Salinity Stats
    logical :: salstats
    integer :: nsalstatcount
    real(ikind) :: tsalstat(3)  !(start time [hrs], end time [hrs], calc interval [hrs])
    real(ikind), allocatable :: salmax(:) !Maximum [ppt]
    real(ikind), allocatable :: salmin(:) !Minimum [ppt]
    real(ikind), allocatable :: salavg(:) !Average [ppt]
    real(ikind), allocatable :: rsSalm(:) !Residuals
    real(ikind), allocatable :: nsalwet(:) !Number of wet steps in the current salinity statistics period (per cell)

    !Temperature Stats
    logical :: heatstats
    integer :: nheatstatcount
    real(ikind) :: theatstat(3)  !(start time [hrs], end time [hrs], calc interval [hrs])
    real(ikind), allocatable :: heatmax(:) !Maximum [deg C]
    real(ikind), allocatable :: heatmin(:) !Minimum [deg C]
    real(ikind), allocatable :: heatavg(:) !Average [deg C]
    real(ikind), allocatable :: rsheatm(:) !Residuals

    !Wave Stats
    logical :: wavestats
    integer :: nwavestatcount
    real(ikind) :: twavstat(3)  ![start time (hrs)] [end time (hrs)] [calc interval (hrs)]
    real(ikind), allocatable :: whgtmax(:)    !Maximum significant wave height [m]
    real(ikind), allocatable :: whgtmean(:)   !Mean significant wave height [m]
    real(ikind), allocatable :: whgtmeanx(:) !Mean significant wave height x-component [m]
    real(ikind), allocatable :: whgtmeany(:) !Mean significant wave height x-component [m]
    real(ikind), allocatable :: wpermean(:)  !Mean wave period [s]
    real(ikind), allocatable :: ursellmax(:) !Maximum Ursell number Ur = H*L^2/h^3 < 100 for linear waves
    real(ikind), allocatable :: wdissmax(:)   !Maximum wave dissipation
    real(ikind), allocatable :: nwavewet(:)   !Number of wet steps in the current wave statistics period (per cell)
    
contains

!*********************************************************************
    function stat_period_done(t,tstart,tend,nper) result(done)
! Returns .true. when the current statistics period has been completed.
! A period is (tend-tstart) long and the periods repeat after tstart.
! The test is made against the end of the next period so that it is not
! missed when the end of the period is not an exact multiple of the time step.
! The period is then written at the first time step on or after its end.
!
! t      - Current time [sec]
! tstart - Start time [sec]
! tend   - End time [sec]
! nper   - Number of periods already written. Set to -1 before the first
!          call, in which case it is initialized from the current time so
!          that a hot start in the middle of a period is handled.
!*********************************************************************
    implicit none
    real(8), intent(in)    :: t,tstart,tend  !Double precision, since the simulation time (timesecs) is double
    integer, intent(inout) :: nper
    logical :: done
    real(8) :: dur

    done = .false.
    dur = tend - tstart
    if(dur<=0.0d0) return
    if(nper<0) nper = max(0,floor((t-tstart+1.0d-4)/dur))
    if(t+1.0d-4>=tstart+dble(nper+1)*dur)then
      done = .true.
      nper = nper + 1
    endif

    return
    end function stat_period_done

end module stat_def