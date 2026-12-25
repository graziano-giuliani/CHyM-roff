module mod_param

  implicit none

  integer, parameter :: lntypes = 110
  integer, parameter :: ocean = 15
  integer, parameter :: lake = 14

  ! Conversion factor of the input runoff to mm/s (kg m-2 s-1):
  ! 1.0 for CORDEX, 1000/3600 for the original ERA5 data in m/h
  real :: convfac = 1.0
  ! fill value of the output fields, as in CORDEX
  real, parameter :: fillvalue = 1.0e20
  integer :: iostep , irstep , iqstep, ivar , rvar , qvar
  integer :: nlc,nbc,nlon,nlat
  integer :: inirun,step,yday,time,oldyear, ical
  integer :: hourstep, sdate, edate ,dstep
  integer :: hour,day,month,year,now
  character(len=256) :: tdnstk,tdninp
  character(len=256) :: tdnini,tdnsim
  ! Reservoir table (empty: no reservoirs) and initial filling (fraction of
  ! capacity) of active reservoirs found empty at start
  character(len=256) :: tdnres = ' '
  ! Natural lake table (run/hydrolakes_to_lakes.py), ' ' = no lakes
  character(len=256) :: tdnlak = ' '
  ! Monthly irrigation water consumption on the CHyM grid (m3/s per cell,
  ! run/isimip_irrigation.py), ' ' = no irrigation
  character(len=256) :: tdnirr = ' '
  ! Global attributes of the output files (namelist metadata, optional)
  character(len=256) :: title = 'CHyM-roff river discharge'
  character(len=256) :: institution = ' '
  character(len=256) :: institute_id = ' '
  character(len=256) :: contact = ' '
  character(len=256) :: project_id = ' '
  character(len=256) :: domain = ' '
  character(len=256) :: driving_model_id = ' '
  character(len=256) :: driving_experiment_name = ' '
  character(len=256) :: experiment_id = ' '
  character(len=256) :: references = ' '
  character(len=512) :: comment = ' '
  real :: resfill = 0.5
  character(len=32) :: calendar
  character(len=256) :: filename,filenamerst,filenameqmax
  integer :: jahr1, jahr2, jahr3, jahr4
  integer :: isread, iorstfreq
  integer, dimension(12) :: mesi = &
      [ 31 , 28 , 31 , 30 , 31 , 30 , 31 , 31 , 30 , 31 , 30 , 31 ]

  integer, parameter :: lu = 11
  integer, dimension(9), parameter :: ir = [-1, 0, 1, 1, 1, 0,-1,-1, 0]
  integer, dimension(9), parameter :: jr = [ 1, 1, 1, 0,-1,-1,-1, 0, 0]

  real :: efficiency = 0.95
  ! Share of the irrigation consumption taken from the rivers (the rest
  ! comes from the groundwater, not represented)
  real :: irrfrac = 1.0

  ! Minimum distance (km) between river outlets: river mouths closer than
  ! this are aggregated into the largest outlet nearby (as in CHyM_cpl).
  real :: mouthsep = 25.0
  ! Residence time (days) of the hillslope linear store: the runoff of a
  ! cell passes through it before entering the river (0 = no store).
  ! It is the delay of the soil and the hillslopes, missing in the runoff
  ! of the climate models (calibrated on the GRDC stations: 1.5 days).
  real :: hillslope_k = 0.0
  real :: deltat

  ! area of the chym grid cells
  real, allocatable :: chym_area(:,:)
  real, allocatable :: alfa(:,:)
  integer, allocatable :: fmap(:,:)
  real, allocatable :: accl(:,:)
  integer, allocatable :: luse(:,:)
  ! Irrigation consumption of the current month (m3/s per cell)
  real, allocatable :: irr_dem(:,:)
  logical :: has_irr = .false.
  real, allocatable :: port_sub(:,:)
  ! discharge averaged over the routing sub-steps of an input step (output)
  real, allocatable :: pmean_sub(:,:)
  real, allocatable :: pmeansub1d_n(:)
  real, allocatable :: pmean1d_n(:)
  real, allocatable :: pmean(:,:)
  real, allocatable :: h2o_sub(:,:)
  ! water in the hillslope store (m3)
  real, allocatable :: hsl_sub(:,:)
  real, allocatable :: hsl(:,:)
  real, allocatable :: hsl1d(:), hslsub1d(:), hsl1d_n(:), hslsub1d_n(:)
  real, allocatable :: bwet_sub(:,:)
  real, allocatable :: wkm1_sub(:,:)
  real, allocatable :: port(:,:)
  real, allocatable :: port_out(:,:)
  real, allocatable :: roff_out(:,:)
  real, allocatable :: port_qmaxs(:,:)
  real, allocatable :: wkm1(:,:)
  real, allocatable :: bwet(:,:)
  real, allocatable :: h2o(:,:)
  real, allocatable :: port1d(:)
  real, allocatable :: wkm11d(:)
  real, allocatable :: bwet1d(:)
  real, allocatable :: h2o1d(:)
  real, allocatable :: portsub1d(:)
  real, allocatable :: wkm1sub1d(:)
  real, allocatable :: bwetsub1d(:)
  real, allocatable :: h2osub1d(:)
  real, allocatable :: port1d_n(:)
  real, allocatable :: wkm11d_n(:)
  real, allocatable :: bwet1d_n(:)
  real, allocatable :: h2o1d_n(:)
  real, allocatable :: portsub1d_n(:)
  real, allocatable :: wkm1sub1d_n(:)
  real, allocatable :: bwetsub1d_n(:)
  real, allocatable :: h2osub1d_n(:)
  real, allocatable :: manning(:)
  ! area of the chym grid cells
  real, allocatable :: chym_drai(:,:)
  ! CHyM land-sea mask
  real, allocatable :: chym_lsm(:,:)
  ! CHyM dx
  real, allocatable :: chym_dx(:,:)
  ! CHyM lat
  real, allocatable :: chym_lat(:,:)
  real, allocatable :: corner_lat(:,:,:)
  ! CHyM lon
  real, allocatable :: chym_lon(:,:)
  real, allocatable :: corner_lon(:,:,:)

  real, allocatable :: chym_runoff(:,:)

  ! Integration mask from the static file (1: coupled sea, 2: catchment land,
  ! 0: elsewhere) and mean discharge used to rank the outlets
  integer, allocatable :: chym_mask(:,:)
  real, allocatable :: omdis(:,:)
  logical :: has_omdis = .false.   ! omdis is a mean discharge (m3/s)
  ! For each sea cell receiving water: the outlet cell it is aggregated into
  integer, allocatable :: colx(:,:), coly(:,:)
  ! Volume (m3) leaving each land mouth cell into the coupled sea during the
  ! current input step (local, on the MPI subdomain), its global gather and
  ! the mean discharge (m3/s) at the outlets
  real, allocatable :: seaq_sub(:,:)
  real, allocatable :: seaq(:,:), seaq1d_n(:), seaqsub1d_n(:)
  real, allocatable :: dis_sea(:,:)
  ! Water budget of the routing over the current input step (m3)
  real(8) :: qin, qsea, qout, qsink, qirr, qmin
  ! irrigation demand not met by the river storage (m3)
  real(8) :: qiru

  integer , dimension(3) :: chunksizes

#ifdef NILE
  ! Nile discharge to the sea (m3/s), monthly climatology of the Med-CORDEX
  ! phase 3 protocol (Somot et al., 2023, doi:10.5281/zenodo.8210985)
  real, parameter, dimension(12) :: nile_fresh_flux = &
      [ 336,  396,  407,  399,  472,  615,  &
        634,  557,  412,  373,  372,  352]
  integer :: idamietta = -1
  integer :: jdamietta = -1
  integer :: irosetta = -1
  integer :: jrosetta = -1
  real , parameter :: lat_damietta = 31.52
  real , parameter :: lon_damietta = 31.83
  real , parameter :: lat_rosetta = 31.46
  real , parameter :: lon_rosetta = 30.36
  ! Sea cells receiving the prescribed Nile discharge (global indices)
  integer :: idam_sea = -1, jdam_sea = -1
  integer :: iros_sea = -1, jros_sea = -1
#endif

!
!-----------------------------------------------------------------------
!     CHyM model netCDF data type
!-----------------------------------------------------------------------
!
  type CHyM_IO
    integer :: ncid
    integer, allocatable :: dimid(:)
    integer, allocatable :: varid(:)
  end type CHyM_IO
!
  type(CHyM_IO) :: chymout, chymrst, chymqmax

  contains

  logical function is_inbox(lat,lon,clat,clon)
    implicit none
    real, intent(in) :: lat, lon
    real, dimension(4), intent(in) :: clat, clon
    real :: m1, b1, m2, b2, m3, b3, m4, b4
    logical :: l1, l2, l3, l4
    is_inbox = .false.

    ! ASSUME NON PATOLOGICAL CASES, i.e. clon, clat proper quadrilater.
    if ( clat(1) /= clat(2) ) then
      m1 = (clat(1)-clat(2))/(clon(1)-clon(2))
      b1 = (clon(1)*clat(2)-clon(2)*clat(1))/(clon(1)-clon(2))
      l1 = (lat > m1*lon+b1)
    else
      l1 = lat > clat(1)
    end if
    if ( clat(3) /= clat(4) ) then
      m2 = (clat(3)-clat(4))/(clon(3)-clon(4))
      b2 = (clon(3)*clat(4)-clon(4)*clat(3))/(clon(3)-clon(4))
      l2 = lat < m2*lon+b2
    else
      l2 = lat < clat(3)
    end if
    if ( clon(1) /= clon(4) ) then
      m3 = (clon(1)-clon(4))/(clat(1)-clat(4))
      b3 = (clat(1)*clon(4)-clat(4)*clon(1))/(clat(1)-clat(4))
      l3 = lon > m3*lat+b3
    else
      l3 = lon > clon(1)
    end if
    if ( clon(2) /= clon(3) ) then
      m4 = (clon(2)-clon(3))/(clat(2)-clat(3))
      b4 = (clat(2)*clon(3)-clat(3)*clon(2))/(clat(2)-clat(3))
      l4 = lon < m4*lat+b4
    else
      l4 = lon < clon(3)
    end if
    is_inbox = l1 .and. l2 .and. l3 .and. l4
  end function is_inbox

  subroutine find_nearest_land(i,j,ii,jj)
    implicit none
    integer, intent(in) :: i, j
    integer, intent(out) :: ii, jj
    if ( luse(i,j) /= ocean ) then
      ii = i
      jj = j
    else
      if ( all(luse(i-1:i+1,j-1:j+1) == ocean) ) then
        print *, 'No land point found! Will modify landmask!'
        ii = i
        jj = j
        return
      end if
      do jj = j-1, j+1
        do ii = i-1, i+1
          if ( luse(ii,jj) /= ocean ) then
            return
          end if
        end do
      end do
    end if
  end subroutine find_nearest_land

  subroutine find_nearest_ocean(i,j,ii,jj)
    implicit none
    integer, intent(in) :: i, j
    integer, intent(out) :: ii, jj

    if ( luse(i,j) == ocean ) then
      ii = i
      jj = j
    else
      if ( all(luse(i-1:i+1,j-1:j+1) /= ocean) ) then
        print *, 'No ocean point found! Will modify landmask!'
        ii = i
        jj = j
        return
      end if
      do jj = j-1, j+1
        do ii = i-1, i+1
          if ( luse(ii,jj) == ocean ) then
            return
          end if
        end do
      end do
    end if
  end subroutine find_nearest_ocean
end module mod_param
