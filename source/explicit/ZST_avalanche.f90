!***********************************************************************
      subroutine ST_avalanche()
!***********************************************************************
      use EXP_Global_def,    only: nce, ncn, ncs, ncw
      USE EXP_transport_def, only: qsx, qsy, rate_avalanche
      use flow_def, only: iwet
      use sed_def,  only: a_repose
      use size_def, only: ncells, ncellsD
      use geo_def, only: dx,dy,zb,cell2cell

      !USE SYNOPTIC_VARS    !Alex, Sep 23, 2009
      implicit none
      !local vars
      integer i
      real slope,q_aval
      !Phase-1 (own-index-only) results: dqsxself/dqsyself are cell i's own
      !contribution to qsx(i)/qsy(i); pushxe/pushyn are what cell i would
      !push onto its EAST/NORTH neighbor's own qsx/qsy slot. Splitting the
      !push out instead of writing qsx(nce)/qsy(ncn) directly avoids the
      !race: nce is itself some other thread's own loop index, and its own
      !east-side check can ALSO try to accumulate into qsx(nce) at the same
      !time (two legitimately-additive contributions racing on one scalar).
      !Phase 2 below gathers each cell's own contribution plus whatever its
      !WEST/SOUTH neighbor pushed onto it - own-index writes only.  MEB 2026
      real dqsxself(ncells),dqsyself(ncells)
      real pushxe(ncellsD),pushyn(ncellsD)

      !avalanching - add avalanche flux to qsx or qsy
      !rate is set so that avalanche of 5% of excess slope
      !will be reduced in the next time step

      !pushxe/pushyn are read in phase 2 at a neighbor's index, which can
      !land in the ghost-cell range (>ncells) that phase 1 never visits as
      !its own loop index - zero that range explicitly since these are
      !automatic arrays with no default initialization.  MEB 2026
      if(ncellsD>ncells) then
        pushxe(ncells+1:ncellsD) = 0.0
        pushyn(ncells+1:ncellsD) = 0.0
      endif

!$OMP PARALLEL DO PRIVATE (NCE,NCN,SLOPE,Q_AVAL)
      do i=1,ncells
        dqsxself(i) = 0.0
        dqsyself(i) = 0.0
        pushxe(i) = 0.0
        pushyn(i) = 0.0
        nce = cell2cell(2,i)
        ncn = cell2cell(1,i)
        slope = 2*(-zb(nce)+zb(i))/(dx(i)+dx(nce))
        if(slope.gt.a_repose) then  !transport will occurr
          q_aval = (slope-a_repose)
          q_aval = min(q_aval,rate_avalanche)          !/(1./dx(i)+1./dx(nce))
          if(iwet(nce).eq. 1 .or. iwet(i) .eq. 1 ) then
            dqsxself(i) = q_aval  !*0.01/tsed_elapse  !cr 8/25/08
          endif
        elseif(slope.lt.-a_repose) then
          q_aval = (a_repose+slope) !  /(1./dx(i)+1./dx(nce))
          q_aval = max(q_aval,-rate_avalanche)
          if(iwet(nce) .eq. 1 .or. iwet(i) .eq. 1 ) then
            pushxe(i) = q_aval !*0.01/tsed_elapse  !cr 8/25/08  !added to qsx(nce) in phase 2
          endif
        endif

        slope = 2*(-zb(ncn)+zb(i))/(dy(i)+dy(ncn))
        if(slope.gt.a_repose) then  !transport will occur
          q_aval = (slope-a_repose) !*(dy(i)+dy(ncn)))
          q_aval = min(q_aval,rate_avalanche)  !    /(1./dy(i)+1./dy(ncn))
          if(iwet(ncn) .eq. 1 .or. iwet(i) .eq. 1 ) then
            dqsyself(i) = q_aval  !*0.01  !/tsed_elapse                    !cr 8/25/08
          endif
        elseif(slope.lt.-a_repose) then
          q_aval = (a_repose+slope)   !      /(1./dy(i)+1./dy(ncn))
          q_aval = max(q_aval,-rate_avalanche)
          if(iwet(ncn) .eq. 1 .or. iwet(i) .eq. 1 ) then
            pushyn(i) = q_aval  !*0.01  !/tsed_elapse  !added to qsy(ncn) in phase 2
          endif
        endif
      enddo
!$OMP END PARALLEL DO

      !Phase 2: gather - each cell adds its own contribution plus whatever
      !its west/south neighbor pushed onto it. Pushes targeting a ghost/
      !boundary cell (east or north neighbor > ncells) are intentionally
      !not gathered back: ghost-cell qsx/qsy values are never read
      !downstream (ST_bed_changes_3 only follows a neighbor relationship
      !when it is <= ncells), so this matches the original's observable
      !behavior while avoiding having to reconstruct a ghost cell's
      !connectivity (ghost cells only carry a single generic link, not the
      !full N/E/S/W set interior cells have).  MEB 2026
!$OMP PARALLEL DO PRIVATE (NCW,NCS)
      do i=1,ncells
        ncw = cell2cell(4,i)
        ncs = cell2cell(3,i)
        qsx(i) = qsx(i) + dqsxself(i) + pushxe(ncw)
        qsy(i) = qsy(i) + dqsyself(i) + pushyn(ncs)
      enddo
!$OMP END PARALLEL DO

      return
      end subroutine
