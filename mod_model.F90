module mod_model

  use mod_param
  use mod_mpimess
  use mod_varandtypes
  use mod_reservoir

  implicit none
  private

  public :: chymmodel
#ifdef NILE
  public :: mval
#endif

  contains

    subroutine chymmodel(chym_runoff,imon,iday)
      implicit none
      real, intent(in) :: chym_runoff(:,:)
      integer, intent(in) :: imon, iday
      logical :: first
      data first /.true./
      save first

      integer :: i,j,ii,jj,idir
      logical :: owned
      integer,save :: i1,i2,j1,j2
      real :: rainload,dm,hfac

      if (first) then
         first=.false.
         call mpi_barrier(mycomm,mpierr)
         i1 = ide1gb+1
         i2 = ide2gb-1
         j1 = jde1gb+1
         j2 = jde2gb-1
         if (ma%has_bdytop) i2 = ide2gb
         if (ma%has_bdybottom) i1 = ide1gb
         if (ma%has_bdyleft) j1 = jde1gb
         if (ma%has_bdyright) j2 = jde2gb
      endif
      call exchange_bdy(h2o_sub(jde1gb:jde2gb,ide1gb:ide2gb),2,jde1,     &
         jde2,ide1,ide2,jde1gb,jde2gb,ide1gb,ide2gb)
      call exchange_bdy(bwet_sub(jde1gb:jde2gb,ide1gb:ide2gb),2,jde1,    &
         jde2,ide1,ide2,jde1gb,jde2gb,ide1gb,ide2gb)
      call exchange_bdy(port_sub(jde1gb:jde2gb,ide1gb:ide2gb),2,jde1,    &
         jde2,ide1,ide2,jde1gb,jde2gb,ide1gb,ide2gb)
      ! Note: j is the longitude index, i the latitude index. Budget sums
      ! are taken only on the cells this rank owns (the loops also cover
      ! part of the halo).
      do i = i1, i2
        do j = j1, j2
          idir = fmap(j,i)
          if (luse(j,i) /= ocean .and. idir >= 1 .and. idir <= 8) then
            owned = ( j >= jde1 .and. j <= jde2 .and. &
                      i >= ide1 .and. i <= ide2 )
            if ( res_active(resid(j,i)) ) then
              ! Dam: release rule instead of the linear reservoir
              dm = res_outflow(resid(j,i), h2o_sub(j,i), deltat)
              res(resid(j,i))%dmlast = dm
            else
              dm = efficiency*port_sub(j,i)*deltat
              if ( dm > efficiency * h2o_sub(j,i) ) then
                dm = efficiency * h2o_sub(j,i)
              end if
            end if
            wkm1_sub(j,i) = wkm1_sub(j,i) - dm
            jj = j+ir(idir)
            ii = i+jr(idir)
            if ( luse(jj,ii) == ocean ) then
              if ( chym_mask(jj,ii) == 1 ) then
                ! Into the coupled sea: kept on the mouth (land) cell, so
                ! that it stays on this rank, mapped to the outlet later
                seaq_sub(j,i) = seaq_sub(j,i) + dm
                if ( owned ) qsea = qsea + dm
              else
                ! Out of the catchments
                if ( owned ) qout = qout + dm
              end if
            else if ( fmap(jj,ii) < 1 .or. fmap(jj,ii) > 8 ) then
              ! Endorheic sink (fdm = 9) or broken loop (fdm = 0)
              if ( owned ) qsink = qsink + dm
            else
              wkm1_sub(jj,ii) = wkm1_sub(jj,ii) + dm
            end if
          end if
        end do
      end do
      call exchange_bdy(wkm1_sub(jde1gb:jde2gb,ide1gb:ide2gb),2,jde1,   &
           jde2,ide1,ide2,jde1gb,jde2gb,ide1gb,ide2gb)
      ! fraction of the hillslope store released in a step (exact for a
      ! linear store)
      hfac = 1.0
      if ( hillslope_k > 0.0 ) hfac = 1.0 - exp(-deltat/(hillslope_k*86400.0))
      do i = i1, i2
        do j = j1, j2
          idir = fmap(j,i)
          if (luse(j,i) /= ocean .and. idir >= 1 .and. idir <= 8) then
             ! m3 of water recharge in the  grid cell
             rainload = chym_area(j,i)*1.0e+06*(chym_runoff(j,i))*deltat
             owned = ( j >= jde1 .and. j <= jde2 .and. &
                       i >= ide1 .and. i <= ide2 )
             if ( owned ) qin = qin + rainload
             if ( hillslope_k > 0.0 ) then
               ! The runoff goes through the hillslope store first
               hsl_sub(j,i) = hsl_sub(j,i) + rainload
               rainload = hfac * hsl_sub(j,i)
               hsl_sub(j,i) = hsl_sub(j,i) - rainload
             end if
             h2o_sub(j,i) = h2o_sub(j,i) + wkm1_sub(j,i) + rainload
             if ( h2o_sub(j,i) < 0.0 ) then
               if ( owned ) qmin = qmin - h2o_sub(j,i)
               h2o_sub(j,i) = 0.0
             end if
             if ( has_irr ) then
               ! Irrigation consumption, from the river (or reservoir)
               ! storage of the cell, as far as there is water
               dm = irrfrac*irr_dem(j,i)*deltat
               if ( dm > 0.0 ) then
                 if ( dm > h2o_sub(j,i) ) then
                   if ( owned ) qiru = qiru + (dm - h2o_sub(j,i))
                   dm = h2o_sub(j,i)
                 end if
                 h2o_sub(j,i) = h2o_sub(j,i) - dm
                 if ( owned ) qirr = qirr + dm
               end if
             end if
             if ( res_active(resid(j,i)) ) then
               ! Dam cell: evaporation and withdrawal from the reservoir;
               ! port reports the release (the storage is not a river).
               call res_update(resid(j,i), h2o_sub(j,i),                &
                      wkm1_sub(j,i)+res(resid(j,i))%dmlast+rainload,    &
                      res(resid(j,i))%dmlast, imon, deltat, owned)
               bwet_sub(j,i) = h2o_sub(j,i) / chym_dx(j,i)
               port_sub(j,i) = res(resid(j,i))%dmlast / deltat
               cycle
             end if
             bwet_sub(j,i) = h2o_sub(j,i) / chym_dx(j,i)
             port_sub(j,i) = alfa(j,i) * bwet_sub(j,i)
          end if
        end do
      end do
      ! The prescribed Nile discharge is applied at the sea outlets after
      ! the routing (see chym_run), not by overwriting port at land cells:
      ! that outflow was limited by the (small) local storage.
    end subroutine chymmodel

#ifdef NILE

  real function mval(series,imon,iday)
    implicit none
    integer , intent(in) :: imon, iday
    real, dimension(12) :: series
    integer :: imonp, imonn
    real :: w1, w2, w3
    real :: fm, hm
    real, dimension(12), parameter :: mpd = &
     [ 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 ]
    imonp = imon - 1
    imonn = imon + 1
    if ( imonp < 1 ) imonp = 12
    if ( imonn > 12 ) imonn = 1
    fm = mpd(imon)
    hm = fm/2.0
    if ( iday < hm ) then
      w1 = 0.5 - (iday-1+0.5)/fm
      w2 = 1.0 - w1
      w3 = 0.0
    else
      w1 = 0.0
      w2 = 1.0 - (iday-hm+0.5)/fm
      w3 = 1.0 - w2
    end if
    mval = ( w1 * series(imonp) + &
             w2 * series(imon)  + &
             w3 * series(imonn) )
  end function mval
#endif

end module mod_model
