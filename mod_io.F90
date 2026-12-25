
module mod_io

  use, intrinsic :: iso_fortran_env
  use mpi
  use mod_param
  use mod_mpimess
  use mod_varandtypes
  use mod_time

  implicit none
  private

  integer , dimension(4) , save :: icount , istart

  public :: read_config
  public :: read_init
  public :: read_runoff
  public :: read_irrigation
  public :: createfile , closefile
  public :: createfile_rst
  public :: createfile_qmax
  public :: add_timestep, add_timestep_bnds
  public :: createnc1
  public :: createnc2
  ! name of the restart file written by the last call of createnc2
  ! (blank: none written)
  character(len=256), public :: rst_written = ' '
  public :: createnc3
  public :: write_dynvar

  interface write_dynvar
    module procedure write_dynvar_real
    module procedure write_dynvar_integer2
    module procedure write_dynvar_integer4
  end interface write_dynvar

  integer :: year0, month0, day0, hour0
  integer :: year1, month1, day1, hour1
  character(len=6) , dimension(12) :: xmese
  character(len=10) :: amese
  character(len=4) :: xyear
  character(len=2) :: xmonth
  logical :: bisest
  character(len=32) :: isodate0 , isodate1
  character(len=64) :: timeunit

  contains

    subroutine read_config(ifile)
      implicit none
!
!-----------------------------------------------------------------------
!     Imported variable declarations
!-----------------------------------------------------------------------
!
      character(len=*) , intent(in) :: ifile
!
!-----------------------------------------------------------------------
!     Local variable declarations
!-----------------------------------------------------------------------
!
      integer :: iretval
      integer :: lun

      namelist /iniparam/ convfac, efficiency, irrfrac, &
              mouthsep, resfill, hillslope_k
      namelist /inputparam/ isread, inirun, yday, dstep, step, &
                            tdninp, tdnini, tdnstk, tdnres, tdnlak, tdnirr
      namelist /outparam/ iorstfreq, tdnsim
      namelist /timeparam/ sdate, edate, calendar
      namelist /metadata/ title, institution, institute_id, contact, &
              project_id, domain, driving_model_id,                 &
              driving_experiment_name, experiment_id, references, comment
!
!-----------------------------------------------------------------------
!     Read parameters
!-----------------------------------------------------------------------
!
      open(newunit=lun, file=ifile, status='old', &
           action='read', iostat=iretval)
      if ( iretval /= 0 ) then
        write(error_unit,*) 'Error opening namelist file'//trim(ifile)
        stop
      end if
      read(lun, nml=iniparam, iostat=iretval)
      if ( iretval /= 0 ) then
        write(error_unit,*) 'Error reading iniparam namelist'
        stop
      end if
      rewind(lun)
      read(lun, nml=inputparam, iostat=iretval)
      if ( iretval /= 0 ) then
        write(error_unit,*) 'Error reading inputparam namelist'
        stop
      end if
      rewind(lun)
      iorstfreq = 2 ! monthly
      read(lun, nml=outparam, iostat=iretval)
      if ( iretval /= 0 ) then
        write(error_unit,*) 'Error reading outparam namelist'
        stop
      end if
      rewind(lun)
      read(lun, nml=timeparam, iostat=iretval)
      if ( iretval /= 0 ) then
        write(error_unit,*) 'Error reading timeparam namelist'
        stop
      end if
      ! optional: global attributes of the output files
      rewind(lun)
      read(lun, nml=metadata, iostat=iretval)
      if ( iretval > 0 ) then
        write(error_unit,*) 'Error reading metadata namelist'
        stop
      end if
      jahr1 = sdate/1000000
      jahr2 = (sdate-jahr1*1000000)/10000
      jahr3 = (sdate-(jahr1*1000000+jahr2*10000))/100
      jahr4 = sdate-(jahr1*1000000+jahr2*10000+jahr3*100)

      time = sdate
      if (  trim(calendar) == "gregorian" &
       .or. trim(calendar) == "proleptic" &
       .or. trim(calendar) == "Gregorian" &
       .or. trim(calendar) == "standard"  &
       .or. trim(calendar) == "proleptic_gregorian") then

        ical = 0
      else if (trim(calendar) == "no_leap" .or. &
               trim(calendar) == "noleap" .or. &
               trim(calendar) == "365_day") then
        ical = 1
      else if (trim(calendar) == "360_day") then
        ical = 2
      else
        print*,"ERROR please define calendar!"
        call exit(1)
      end if

      if ( myid == 0 ) then
        print *, 'Config read in.'
      end if
    end subroutine read_config

    subroutine read_init()
      use netcdf
      implicit none
      integer :: ncid, dimid, varid
      integer :: i , j, idir, ii, jj, nout
      logical :: has_msk, has_dis

!
!-----------------------------------------------------------------------
!     Open, read and close static file
!-----------------------------------------------------------------------
!
      if (myid == 0 ) then
        print*,"Reading Static Data file:", trim(tdnstk)
        call nio_check(nf90_open(trim(tdnstk),                        &
           nf90_nowrite, ncid),1)

        call nio_check(nf90_inq_dimid(ncid,'lon',dimid),1)
        call nio_check(nf90_inquire_dimension(ncid,dimid,len=nlon),1)
        call nio_check(nf90_inq_dimid(ncid,'lat',dimid),1)
        call nio_check(nf90_inquire_dimension(ncid,dimid,len=nlat),1)
        print *, "DIMENSIONS : ", nlon,  ' x ', nlat
      end if

      call mpi_bcast(nlon,1,MPI_INT,0,mycomm,mpierr)
      call mpi_bcast(nlat,1,MPI_INT,0,mycomm,mpierr)

      nbc = nlat
      nlc = nlon
      if (myid == 0 ) then
        print *, 'Allocating space.'
      end if
      if (.not. allocated(alfa)) allocate(alfa(nlc,nbc))
      if (.not. allocated(fmap)) allocate(fmap(nlc,nbc))
      if (.not. allocated(accl)) allocate(accl(nlc,nbc))
      if (.not. allocated(luse)) allocate(luse(nlc,nbc))
      if (.not. allocated(irr_dem)) allocate(irr_dem(nlc,nbc))
      if (.not. allocated(port)) allocate(port(nlc,nbc))
      if (.not. allocated(port_out)) allocate(port_out(nlc,nbc))
#ifdef RUNOFF
      if (.not. allocated(roff_out)) allocate(roff_out(nlc,nbc))
#endif
      if (.not. allocated(port_qmaxs)) allocate(port_qmaxs(nlc,nbc))
      if (.not. allocated(wkm1)) allocate(wkm1(nlc,nbc))
      if (.not. allocated(bwet)) allocate(bwet(nlc,nbc))
      if (.not. allocated(h2o)) allocate(h2o(nlc,nbc))
      if (.not. allocated(hsl)) allocate(hsl(nlc,nbc))
      hsl = 0.0
      if (.not. allocated(wkm1)) allocate(wkm1(nlc,nbc))
      if (.not. allocated(bwet)) allocate(bwet(nlc,nbc))
      if (.not. allocated(h2o)) allocate(h2o(nlc,nbc))
      if (.not. allocated(chym_area)) allocate(chym_area(nlc,nbc))
      if (.not. allocated(chym_drai)) allocate(chym_drai(nlc,nbc))
      if (.not. allocated(chym_lsm)) allocate(chym_lsm(nlc,nbc))
      if (.not. allocated(chym_dx)) allocate(chym_dx(nlc,nbc))
      if (.not. allocated(chym_lat)) allocate(chym_lat(nlc,nbc))
      if (.not. allocated(chym_lon)) allocate(chym_lon(nlc,nbc))
      if (.not. allocated(corner_lon)) allocate(corner_lon(4,nlc,nbc))
      if (.not. allocated(corner_lat)) allocate(corner_lat(4,nlc,nbc))
      if (.not. allocated(manning)) allocate(manning(lntypes))
      if (.not. allocated(chym_mask)) allocate(chym_mask(nlc,nbc))
      if (.not. allocated(omdis)) allocate(omdis(nlc,nbc))
      if (.not. allocated(colx)) allocate(colx(nlc,nbc))
      if (.not. allocated(coly)) allocate(coly(nlc,nbc))
      if (.not. allocated(seaq)) allocate(seaq(nlc,nbc))
      if (.not. allocated(dis_sea)) allocate(dis_sea(nlc,nbc))
      seaq = 0.0
      dis_sea = 0.0

      port = 0
      wkm1 = 0
      bwet = 0
      h2o = 0
      port_qmaxs = 0

      if (myid == 0 ) then

        print *, 'Reading data from static file...'

        call nio_check(nf90_inq_varid(ncid, 'manning', varid),1)
        call nio_check(nf90_get_var(ncid, varid, manning),1)

        call nio_check(nf90_inq_varid(ncid, 'lon', varid),2)
        call nio_check(nf90_get_var(ncid, varid, chym_lon),3)

        call nio_check(nf90_inq_varid(ncid, 'corner_lon', varid),2)
        call nio_check(nf90_get_var(ncid, varid, corner_lon),3)

        call nio_check(nf90_inq_varid(ncid, 'lat', varid),4)
        call nio_check(nf90_get_var(ncid, varid, chym_lat),5)

        call nio_check(nf90_inq_varid(ncid, 'corner_lat', varid),4)
        call nio_check(nf90_get_var(ncid, varid, corner_lat),5)

        call nio_check(nf90_inq_varid(ncid, 'fdm', varid),6)
        call nio_check(nf90_get_var(ncid, varid, fmap(:,:)),7)

        call nio_check(nf90_inq_varid(ncid, 'acc', varid),8)
        call nio_check(nf90_get_var(ncid, varid, accl(:,:)),9)

        call nio_check(nf90_inq_varid(ncid, 'lus', varid),10)
        call nio_check(nf90_get_var(ncid, varid, luse(:,:)),11)

        call nio_check(nf90_inq_varid(ncid, 'alf', varid),12)
        call nio_check(nf90_get_var(ncid, varid, alfa(:,:)),13)

        call nio_check(nf90_inq_varid(ncid, 'aer', varid),14)
        call nio_check(nf90_get_var(ncid, varid, chym_area(:,:)),15)

        call nio_check(nf90_inq_varid(ncid, 'dra', varid),16)
        call nio_check(nf90_get_var(ncid, varid, chym_drai(:,:)),17)

        ! Integration mask: without it every ocean cell counts as sea
        has_msk = ( nf90_inq_varid(ncid, 'msk', varid) == nf90_noerr )
        if ( has_msk ) then
          call nio_check(nf90_get_var(ncid, varid, chym_mask(:,:)),17)
        else
          print *, 'No msk in static file: all ocean cells are sea.'
          where ( luse == ocean )
            chym_mask = 1
          elsewhere
            chym_mask = 2
          end where
        end if
        ! Mean discharge ranks the outlets (as omdis in CHyM_cpl); without
        ! it the drainage area is used.
        has_dis = ( nf90_inq_varid(ncid, 'dis', varid) == nf90_noerr )
        has_omdis = has_dis
        if ( has_dis ) then
          call nio_check(nf90_get_var(ncid, varid, omdis(:,:)),17)
          where ( omdis > 1.0e10 .or. omdis < 0.0 ) omdis = 0.0
        else
          print *, 'No dis in static file: outlets ranked by drainage area.'
          omdis = chym_drai
        end if

        call nio_check(nf90_close(ncid),18)

        print *, 'Done!'

      end if
!
!-----------------------------------------------------------------------
!     Open, read and close restart file
!-----------------------------------------------------------------------
!
      call mpi_bcast(manning,lntypes,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(chym_lon,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(chym_lat,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(corner_lat,4*nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(corner_lon,4*nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(fmap,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(accl,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(alfa,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(luse,nbc*nlc,MPI_INT, 0,mycomm,mpierr)
      call mpi_bcast(chym_area,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(chym_drai,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(chym_mask,nbc*nlc,MPI_INT, 0,mycomm,mpierr)
      call mpi_bcast(omdis,nbc*nlc,MPI_REAL, 0,mycomm,mpierr)
      call mpi_bcast(has_omdis,1,MPI_LOGICAL, 0,mycomm,mpierr)
      call mpi_barrier(mycomm,mpierr)

      ! River mouths, as in CHyM_cpl: every land cell draining into the
      ! coupled sea (chym_mask == 1), whatever its drainage area. chym_lsm
      ! holds, on the sea cell, the largest mean discharge draining into it.
      ! Computed identically on every rank (all arrays are global here).
      chym_lsm = 0.0
      do j = 2 , nbc-1
        do i = 2, nlc-1
          idir = fmap(i,j)
          if ( luse(i,j) /= ocean .and. idir >= 1 .and. idir <= 8 ) then
            ii = i+ir(idir)
            jj = j+jr(idir)
            if ( luse(ii,jj) == ocean .and. chym_mask(ii,jj) == 1 ) then
              chym_lsm(ii,jj) = max(chym_lsm(ii,jj),omdis(i,j),1.0)
            end if
          end if
        end do
      end do
#ifdef NILE
      do j = 2 , nbc-1
        do i = 2, nlc-1
          if ( is_inbox(lat_damietta,lon_damietta, &
                corner_lat(:,i,j),corner_lon(:,i,j)) ) then
            call find_nearest_land(i,j,ii,jj)
            call find_nearest_ocean(ii,jj,idam_sea,jdam_sea)
            if ( chym_lsm(idam_sea,jdam_sea) < 0.5 ) &
              chym_lsm(idam_sea,jdam_sea) = 200.0
          end if
          if ( is_inbox(lat_rosetta,lon_rosetta, &
                corner_lat(:,i,j),corner_lon(:,i,j)) ) then
            call find_nearest_land(i,j,ii,jj)
            call find_nearest_ocean(ii,jj,iros_sea,jros_sea)
            if ( chym_lsm(iros_sea,jros_sea) < 0.5 ) &
              chym_lsm(iros_sea,jros_sea) = 200.0
          end if
        end do
      end do
#endif
      call aggregate_mouths(nout)
      if ( myid == 0 ) then
        print *, 'Number of river outlets to the sea : ', nout
      end if

      do j = 2 , nbc-1
        do i = 2, nlc-1
          idir = fmap(i,j)
          if ( idir >= 1 .and. idir <= 8 ) then
            chym_dx(i,j) = geodistance(chym_lat(i,j),chym_lon(i,j), &
                   chym_lat(i+ir(idir),j+jr(idir)),                 &
                   chym_lon(i+ir(idir),j+jr(idir)))
          end if
        end do
      end do

      if (isread /= 0) then
        if (myid == 0 ) then
          print*, "read chym restart data"
          call chym_inifile()
        end if
      end if
    end subroutine read_init


  subroutine createfile(outname,ncdata)
    use netcdf
    implicit none
    character(len=*) , intent(in) :: outname
    integer, intent(in) :: ncdata
    logical :: fcentury, regular

    fcentury = .true.
    chunksizes(1) = nlon/5
    chunksizes(2) = nlat/5
    chunksizes(3) = 1

!-----------------------------------------------------------------------
!     Create netCDF file
!-----------------------------------------------------------------------
!
    ! dimensions: 1 lon, 2 lat, 3 time, 4 bnds (2), 5 nv (4 corners)
    if (.not. allocated(chymout%dimid)) allocate(chymout%dimid(5))
    ! 1 lon, 2 lat, 3 time, 4 dis, 5 runoff (RUNOFF only), 6 dis_sea,
    ! 7 outlet, 8 time_bnds, 9 lon_bnds, 10 lat_bnds, 11 areacella,
    ! 12 upstream_area
    if (.not. allocated(chymout%varid)) allocate(chymout%varid(12))
!
    call nio_check(nf90_create(trim(outname), nf90_netcdf4,    &
                                chymout%ncid))
!

!
!-----------------------------------------------------------------------
!     Define dimensions
!-----------------------------------------------------------------------
!
    call nio_check(nf90_def_dim(chymout%ncid, 'lon',                  &
                                nlc, chymout%dimid(1)),101)
    call nio_check(nf90_def_dim(chymout%ncid, 'lat',                  &
                                nbc, chymout%dimid(2)),102)
    call nio_check(nf90_def_dim(chymout%ncid, 'time',                 &
                                nf90_unlimited, chymout%dimid(3)),103)
    call nio_check(nf90_def_dim(chymout%ncid, 'bnds', 2,              &
                                chymout%dimid(4)),103)
    call nio_check(nf90_def_dim(chymout%ncid, 'nv', 4,                &
                                chymout%dimid(5)),103)
!
!-----------------------------------------------------------------------
!     Define dimension variables
!-----------------------------------------------------------------------
!
    ! A regular latitude-longitude grid has 1-D coordinates, as in
    ! CORDEX; any other grid has 2-D latitude and longitude.
    regular = all(abs(chym_lon - spread(chym_lon(:,1),2,nbc)) < 1.e-5) .and. &
              all(abs(chym_lat - spread(chym_lat(1,:),1,nlc)) < 1.e-5)
    if ( regular ) then
      call nio_check(nf90_def_var(chymout%ncid, 'lon', nf90_double,   &
                     chymout%dimid(1), chymout%varid(1)),104)
      call nio_check(nf90_def_var(chymout%ncid, 'lon_bnds', nf90_double, &
                     [chymout%dimid(4), chymout%dimid(1)],            &
                     chymout%varid(9)),104)
      call nio_check(nf90_def_var(chymout%ncid, 'lat', nf90_double,   &
                     chymout%dimid(2), chymout%varid(2)),107)
      call nio_check(nf90_def_var(chymout%ncid, 'lat_bnds', nf90_double, &
                     [chymout%dimid(4), chymout%dimid(2)],            &
                     chymout%varid(10)),107)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(1),     &
                     'axis', 'X'),106)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(2),     &
                     'axis', 'Y'),106)
    else
      call nio_check(nf90_def_var(chymout%ncid, 'lon', nf90_real,     &
                     chymout%dimid(1:2), chymout%varid(1)),104)
      call nio_check(nf90_def_var(chymout%ncid, 'lon_bnds', nf90_real, &
                     [chymout%dimid(5), chymout%dimid(1:2)],          &
                     chymout%varid(9)),104)
      call nio_check(nf90_def_var(chymout%ncid, 'lat', nf90_real,     &
                     chymout%dimid(1:2), chymout%varid(2)),107)
      call nio_check(nf90_def_var(chymout%ncid, 'lat_bnds', nf90_real, &
                     [chymout%dimid(5), chymout%dimid(1:2)],          &
                     chymout%varid(10)),107)
    end if
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(1),       &
                   'standard_name', 'longitude'),106)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(1),       &
                   'long_name', 'longitude'),105)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(1),       &
                   'units', 'degrees_east'),106)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(1),       &
                   'bounds', 'lon_bnds'),106)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(2),       &
                   'standard_name', 'latitude'),109)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(2),       &
                   'long_name', 'latitude'),108)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(2),       &
                   'units', 'degrees_north'),109)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(2),       &
                   'bounds', 'lat_bnds'),109)
!
      write(amese,'(i10)') edate
      call gmafromindex(ncdata,hour0,day0,month0,year0)
      write(xyear,'(i4)')year0 ; write(xmonth,'(i2)')month0
      bisest = .false.
      if (MOD(year0,400)==0.or.(MOD(year0,4)==0.and.(.not. &
                 (MOD(year0,100)==0)))) then
        xmese = (/'013124','022924','033124','043024','053124','063024', &
                '073124','083124','093024','103124','113024','123124'/)
        bisest = .true.
      else
        xmese = (/'013124','022824','033124','043024','053124','063024', &
                '073124','083124','093024','103124','113024','123124'/)
      end if
      if ((xyear//xmonth=='199912').and.(edate<1000000) ) then
        fcentury = .false.
      end if
      if (xyear(3:4)//xmese(month0) > amese .and. fcentury) then
         call gmafromindex(edate,hour1,day1,month1,year1)
      else
         call gmafromindex(ncdata,hour1,day1,month1,year1)
        read(xmese(month0)(1:2),'(i2)')month1
        read(xmese(month0)(3:4),'(i2)')day1
        read(xmese(month0)(5:6),'(i2)')hour1
      end if

      write(isodate0,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           year0,'-',month0,'-',day0,' ',hour0,':00:00'
      write(isodate1,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           year1,'-',month1,'-',day1,' ',hour1,':00:00'
      write(timeunit,'(a,i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           'days since ',year0,'-',month0,'-',day0,' ',hour0, &
          ':00:00'

    call global_attributes(chymout%ncid)
    call nio_check(nf90_put_att(chymout%ncid,nf90_global,'date_start',isodate0),111)
    call nio_check(nf90_put_att(chymout%ncid,nf90_global,'date_end',isodate1),112)
    call nio_check(nf90_def_var(chymout%ncid, 'time', nf90_double,       &
                   chymout%dimid(3), chymout%varid(3)),113)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(3),       &
                   'long_name', 'time'),114)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(3),       &
                   'standard_name', 'time'),114)
    call nio_check(nf90_put_att(chymout%ncid, chymout%varid(3),       &
                   'units', timeunit),115)
    call nio_check(nf90_put_att(chymout%ncid,chymout%varid(3),        &
         'calendar',trim(calendar)),116)
    call nio_check(nf90_put_att(chymout%ncid,chymout%varid(3),        &
         'axis','T'),116)
    call nio_check(nf90_put_att(chymout%ncid,chymout%varid(3),        &
         'bounds','time_bnds'),116)
    call nio_check(nf90_def_var(chymout%ncid, 'time_bnds', nf90_double, &
                   [chymout%dimid(4), chymout%dimid(3)],              &
                   chymout%varid(8)),113)
!
!-----------------------------------------------------------------------
!     Define variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_var(chymout%ncid, 'dis', nf90_float,      &
                     chymout%dimid(1:3), chymout%varid(4)),117)
      call nio_check(nf90_def_var_deflate(chymout%ncid,chymout%varid(4),&
           1,1,1),118)
      call nio_check(nf90_def_var_chunking(chymout%ncid,                &
           chymout%varid(4),0, chunksizes),119)
      call nio_check(nf90_def_var_fill(chymout%ncid, chymout%varid(4), &
                     0, fillvalue),121)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4),       &
                     'standard_name',                                 &
                     'water_volume_transport_in_river_channel'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4),       &
                     'long_name', 'River Discharge'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4),       &
                     'units', 'm3 s-1'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4),       &
                     'missing_value', fillvalue),121)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4),       &
                     'cell_methods', 'time: mean'),121)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4),       &
                     'comment', 'Discharge leaving the cell, mean '//  &
                     'over the input time step; missing outside the '//&
                     'river network'),121)
      if ( .not. regular ) &
        call nio_check(nf90_put_att(chymout%ncid, chymout%varid(4), &
                       'coordinates', "lat lon"))
#ifdef RUNOFF
      call nio_check(nf90_def_var(chymout%ncid, 'runoff', nf90_float,      &
                     chymout%dimid(1:3), chymout%varid(5)),117)
      call nio_check(nf90_def_var_deflate(chymout%ncid,chymout%varid(5),&
           1,1,1),118)
      call nio_check(nf90_def_var_chunking(chymout%ncid,                &
           chymout%varid(5),0, chunksizes),119)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(5),       &
                     'units', 'm s-1'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(5),       &
                     'long_name', 'River discharge into the sea per '//&
                     'unit area of the receiving cell'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(5),       &
                     'cell_methods', 'time: mean area: sum'),121)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(5),       &
                     'cell_measures', 'area: areacella'),121)
      if ( .not. regular ) &
        call nio_check(nf90_put_att(chymout%ncid, chymout%varid(5), &
                       'coordinates', "lat lon"))
#endif
      call nio_check(nf90_def_var(chymout%ncid, 'dis_sea', nf90_float,  &
                     chymout%dimid(1:3), chymout%varid(6)),117)
      call nio_check(nf90_def_var_deflate(chymout%ncid,chymout%varid(6),&
           1,1,1),118)
      call nio_check(nf90_def_var_chunking(chymout%ncid,                &
           chymout%varid(6),0, chunksizes),119)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(6),       &
                     'long_name', 'Mean river discharge into the sea '//&
                     'at the outlets over the output interval'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(6),       &
                     'units', 'm3 s-1'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(6),       &
                     'standard_name',                                 &
                     'water_volume_transport_into_sea_water_from_rivers'),120)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(6),       &
                     'cell_methods', 'time: mean'),121)
      if ( .not. regular ) &
        call nio_check(nf90_put_att(chymout%ncid, chymout%varid(6), &
                       'coordinates', "lat lon"))
      call nio_check(nf90_def_var(chymout%ncid, 'outlet', nf90_float,   &
                     chymout%dimid(1:2), chymout%varid(7)),117)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(7),       &
                     'long_name', 'River outlet weight (sum of the '//  &
                     'mean discharge of the aggregated mouths)'),120)
      if ( .not. regular ) &
        call nio_check(nf90_put_att(chymout%ncid, chymout%varid(7), &
                       'coordinates', "lat lon"))
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(7),       &
                     'mouth_separation_km', mouthsep))
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(7),       &
                     'units', 'm3 s-1'))
      call nio_check(nf90_def_var(chymout%ncid, 'areacella', nf90_float, &
                     chymout%dimid(1:2), chymout%varid(11)),117)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(11),      &
                     'standard_name', 'cell_area'))
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(11),      &
                     'long_name', 'Grid-Cell Area'))
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(11),      &
                     'units', 'm2'))
      if ( .not. regular ) &
        call nio_check(nf90_put_att(chymout%ncid, chymout%varid(11), &
                       'coordinates', "lat lon"))
      call nio_check(nf90_def_var(chymout%ncid, 'upstream_area',        &
                     nf90_float, chymout%dimid(1:2), chymout%varid(12)),117)
      call nio_check(nf90_def_var_fill(chymout%ncid, chymout%varid(12), &
                     0, fillvalue),121)
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(12),      &
                     'long_name', 'Area drained at the cell outlet, '// &
                     'the cell included'))
      call nio_check(nf90_put_att(chymout%ncid, chymout%varid(12),      &
                     'units', 'km2'))
      if ( .not. regular ) &
        call nio_check(nf90_put_att(chymout%ncid, chymout%varid(12), &
                       'coordinates', "lat lon"))
!
!-----------------------------------------------------------------------
!     Exit define mode
!-----------------------------------------------------------------------
!
      call nio_check(nf90_enddef(chymout%ncid),124)
!
!-----------------------------------------------------------------------
!     Fill coordinate variables
!-----------------------------------------------------------------------
!
      if ( regular ) then
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(1),   &
                       anint(dble(chym_lon(:,1))*1.0D5)*1.0D-5),125)
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(2),   &
                       anint(dble(chym_lat(1,:))*1.0D5)*1.0D-5),126)
        ! cell edges from the four corners, whatever their order
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(9),   &
                       anint(1.0D5*reshape([minval(corner_lon(:,:,1),1),     &
                                     maxval(corner_lon(:,:,1),1)],    &
                                    [2,nlc], order=[2,1]))*1.0D-5),126)
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(10),  &
                       anint(1.0D5*reshape([minval(corner_lat(:,1,:),1),     &
                                     maxval(corner_lat(:,1,:),1)],    &
                                    [2,nbc], order=[2,1]))*1.0D-5),126)
      else
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(1), chym_lon),125)
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(2), chym_lat),126)
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(9), corner_lon),126)
        call nio_check(nf90_put_var(chymout%ncid, chymout%varid(10), corner_lat),126)
      end if
      call nio_check(nf90_put_var(chymout%ncid, chymout%varid(7), chym_lsm),126)
      call nio_check(nf90_put_var(chymout%ncid, chymout%varid(11), &
                     chym_area*1.0e6),126)
      call nio_check(nf90_put_var(chymout%ncid, chymout%varid(12), &
                     merge(chym_drai+chym_area, fillvalue, chym_mask == 2)),126)
!
!-----------------------------------------------------------------------
!     Sync file
!-----------------------------------------------------------------------
!
      call nio_check(nf90_sync(chymout%ncid),127)
      iostep = 0
   end subroutine createfile

   subroutine createfile_qmax(restname,ncdata)
!
!-----------------------------------------------------------------------
!     Used module declarations
!-----------------------------------------------------------------------
!
      use netcdf
!
      implicit none
!
!-----------------------------------------------------------------------
!     Local variable declarations
!-----------------------------------------------------------------------
!
    character(len=*) , intent(in) :: restname
    integer, intent(in) :: ncdata
    logical :: fcentury
    fcentury = .true.
      chunksizes(1) = nlon/5
      chunksizes(2) = nlat/5
      chunksizes(3) = 1
!
!-----------------------------------------------------------------------
!     Create netCDF file
!-----------------------------------------------------------------------
!
      if (.not. allocated(chymqmax%dimid)) allocate(chymqmax%dimid(3))
      if (.not. allocated(chymqmax%varid)) allocate(chymqmax%varid(5))
!
      call nio_check(nf90_create(trim(restname), nf90_netcdf4,chymqmax%ncid))
!
!-----------------------------------------------------------------------
!     Define dimensions
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_dim(chymqmax%ncid, 'lon', &
                                  nlc, chymqmax%dimid(1)))
      call nio_check(nf90_def_dim(chymqmax%ncid, 'lat', &
                                  nbc, chymqmax%dimid(2)))
      call nio_check(nf90_def_dim(chymqmax%ncid, 'time', &
                                  nf90_unlimited, chymqmax%dimid(3)))
      write(amese,'(i10)') edate
      call gmafromindex(ncdata,hour0,day0,month0,year0)
      write(xyear,'(i4)')year0 ; write(xmonth,'(i2)')month0
      bisest = .false.
      if (MOD(year0,400)==0.or.(MOD(year0,4)==0.and.(.not. &
                 (MOD(year0,100)==0)))) then
        xmese = (/'013124','022924','033124','043024','053124','063024', &
                '073124','083124','093024','103124','113024','123124'/)
        bisest = .true.
      else
        xmese = (/'013124','022824','033124','043024','053124','063024', &
                '073124','083124','093024','103124','113024','123124'/)
      end if
      if ((xyear//xmonth=='199912').and.(edate<1000000) ) then
        fcentury = .false.
      end if
      if (xyear(3:4)//xmese(month0) > amese .and. fcentury) then
         call gmafromindex(edate,hour1,day1,month1,year1)
      else
         call gmafromindex(ncdata,hour1,day1,month1,year1)
        read(xmese(month0)(1:2),'(i2)')month1
        read(xmese(month0)(3:4),'(i2)')day1
        read(xmese(month0)(5:6),'(i2)')hour1
      end if

      write(isodate0,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           year0,'-',month0,'-',day0,' ',hour0,':00:00'
      write(isodate1,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           year1,'-',month1,'-',day1,' ',hour1,':00:00'
      write(timeunit,'(a,i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           'seconds since ',year0,'-',month0,'-',day0,' ',hour0, &
          ':00:00 UTC'
    call nio_check(nf90_put_att(chymqmax%ncid,nf90_global,'date_start',isodate0))
    call nio_check(nf90_put_att(chymqmax%ncid,nf90_global,'date_end',isodate1))

!
!-----------------------------------------------------------------------
!     Define dimension variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_var(chymqmax%ncid, 'lon', nf90_real, &
                     chymqmax%dimid(1:2), chymqmax%varid(1)))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(1), &
                     'long_name', 'Longitude'))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(1), &
                     'units', 'degrees_east'))
!
      call nio_check(nf90_def_var(chymqmax%ncid, 'lat', nf90_real, &
                     chymqmax%dimid(1:2), chymqmax%varid(2)))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(2), &
                     'long_name', 'Latitude'))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(2), &
                     'units', 'degrees_north'))
!
    call nio_check(nf90_def_var(chymqmax%ncid, 'time', nf90_double,       &
                   chymqmax%dimid(3), chymqmax%varid(3)))
    call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(3),       &
                   'long_name', 'Time'))
    call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(3),       &
                   'units', timeunit))
    call nio_check(nf90_put_att(chymqmax%ncid,chymqmax%varid(3),        &
         'calendar',trim(calendar)))

!
!-----------------------------------------------------------------------
!     Define variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_var(chymqmax%ncid, 'qmax', nf90_real, &
                     chymqmax%dimid, chymqmax%varid(4)))
      call nio_check(nf90_def_var_deflate(chymqmax%ncid,chymqmax%varid(4),&
           1,1,1))
      call nio_check(nf90_def_var_chunking(chymqmax%ncid,                &
           chymqmax%varid(4),0, chunksizes))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(4), &
                     'long_name', 'River Qmax'))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(4), &
                     'missing_value', 1.0e20))
      call nio_check(nf90_put_att(chymqmax%ncid, chymqmax%varid(4), &
                     'coordinates', "lat lon"))
!
!-----------------------------------------------------------------------
!     Exit define mode
!-----------------------------------------------------------------------
!
      call nio_check(nf90_enddef(chymqmax%ncid))
!
!-----------------------------------------------------------------------
!     Fill coordinate variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_put_var(chymqmax%ncid, chymqmax%varid(1), chym_lon))
      call nio_check(nf90_put_var(chymqmax%ncid, chymqmax%varid(2), chym_lat))
!
!-----------------------------------------------------------------------
!     Sync file
!-----------------------------------------------------------------------
!
      call nio_check(nf90_sync(chymqmax%ncid))
!
      iqstep = 0
      end subroutine createfile_qmax

      subroutine createfile_rst(restname,ncdata)
!
!-----------------------------------------------------------------------
!     Used module declarations
!-----------------------------------------------------------------------
!
      use netcdf
!
      implicit none
!
!-----------------------------------------------------------------------
!     Local variable declarations
!-----------------------------------------------------------------------
!
    character(len=*) , intent(in) :: restname
    integer, intent(in) :: ncdata
    logical :: fcentury
    fcentury = .true.
      chunksizes(1) = nlon/5
      chunksizes(2) = nlat/5
      chunksizes(3) = 1
!
!-----------------------------------------------------------------------
!     Create netCDF file
!-----------------------------------------------------------------------
!
      if (.not. allocated(chymrst%dimid)) allocate(chymrst%dimid(3))
      if (.not. allocated(chymrst%varid)) allocate(chymrst%varid(6))
!
      call nio_check(nf90_create(trim(restname), nf90_netcdf4,chymrst%ncid))
!
!-----------------------------------------------------------------------
!     Define dimensions
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_dim(chymrst%ncid, 'lon', &
                                  nlc, chymrst%dimid(1)))
      call nio_check(nf90_def_dim(chymrst%ncid, 'lat', &
                                  nbc, chymrst%dimid(2)))
      call nio_check(nf90_def_dim(chymrst%ncid, 'time', &
                                  nf90_unlimited, chymrst%dimid(3)))
      write(amese,'(i10)') edate
      call gmafromindex(ncdata,hour0,day0,month0,year0)
      write(xyear,'(i4)')year0 ; write(xmonth,'(i2)')month0
      bisest = .false.
      if (MOD(year0,400)==0.or.(MOD(year0,4)==0.and.(.not. &
                 (MOD(year0,100)==0)))) then
        xmese = (/'013124','022924','033124','043024','053124','063024', &
                '073124','083124','093024','103124','113024','123124'/)
        bisest = .true.
      else
        xmese = (/'013124','022824','033124','043024','053124','063024', &
                '073124','083124','093024','103124','113024','123124'/)
      end if
      if ((xyear//xmonth=='199912').and.(edate<1000000) ) then
        fcentury = .false.
      end if
      if (xyear(3:4)//xmese(month0) > amese .and. fcentury) then
         call gmafromindex(edate,hour1,day1,month1,year1)
      else
         call gmafromindex(ncdata,hour1,day1,month1,year1)
        read(xmese(month0)(1:2),'(i2)')month1
        read(xmese(month0)(3:4),'(i2)')day1
        read(xmese(month0)(5:6),'(i2)')hour1
      end if

      write(isodate0,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           year0,'-',month0,'-',day0,' ',hour0,':00:00'
      write(isodate1,'(i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           year1,'-',month1,'-',day1,' ',hour1,':00:00'
      write(timeunit,'(a,i0.4,a,i0.2,a,i0.2,a,i0.2,a)') &
           'seconds since ',year0,'-',month0,'-',day0,' ',hour0, &
          ':00:00 UTC'
    call nio_check(nf90_put_att(chymrst%ncid,nf90_global,'date_start',isodate0))
    call nio_check(nf90_put_att(chymrst%ncid,nf90_global,'date_end',isodate1))

!
!-----------------------------------------------------------------------
!     Define dimension variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_var(chymrst%ncid, 'lon', nf90_real, &
                     chymrst%dimid(1:2), chymrst%varid(1)))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(1), &
                     'long_name', 'Longitude'))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(1), &
                     'units', 'degrees_east'))
!
      call nio_check(nf90_def_var(chymrst%ncid, 'lat', nf90_real, &
                     chymrst%dimid(1:2), chymrst%varid(2)))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(2), &
                     'long_name', 'Latitude'))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(2), &
                     'units', 'degrees_north'))
!
    call nio_check(nf90_def_var(chymrst%ncid, 'time', nf90_double,       &
                   chymrst%dimid(3), chymrst%varid(3)))
    call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(3),       &
                   'long_name', 'Time'))
    call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(3),       &
                   'units', timeunit))
    call nio_check(nf90_put_att(chymrst%ncid,chymrst%varid(3),        &
         'calendar',trim(calendar)))

!
!-----------------------------------------------------------------------
!     Define variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_def_var(chymrst%ncid, 'dis', nf90_real, &
                     chymrst%dimid, chymrst%varid(4)))
      call nio_check(nf90_def_var_deflate(chymrst%ncid,chymrst%varid(4),&
           1,1,1))
      call nio_check(nf90_def_var_chunking(chymrst%ncid,                &
           chymrst%varid(4),0, chunksizes))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(4), &
                     'long_name', 'River Discharge'))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(4), &
                     'missing_value', 1.0e20))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(4),       &
                     'coordinates', "lat lon"))
      call nio_check(nf90_def_var(chymrst%ncid, 'h2o', nf90_real, &
                     chymrst%dimid, chymrst%varid(5)))
      call nio_check(nf90_def_var_deflate(chymrst%ncid,chymrst%varid(5),&
           1,1,1))
      call nio_check(nf90_def_var_chunking(chymrst%ncid,                &
           chymrst%varid(5),0, chunksizes))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(5), &
                     'long_name', 'Total water'))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(5), &
                     'missing_value', 1.0e20))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(5),       &
                     'coordinates', "lat lon"))
      call nio_check(nf90_def_var(chymrst%ncid, 'hsl', nf90_real, &
                     chymrst%dimid, chymrst%varid(6)))
      call nio_check(nf90_def_var_deflate(chymrst%ncid,chymrst%varid(6),&
           1,1,1))
      call nio_check(nf90_def_var_chunking(chymrst%ncid,                &
           chymrst%varid(6),0, chunksizes))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(6), &
                     'long_name', 'Water in the hillslope store'))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(6), &
                     'units', 'm3'))
      call nio_check(nf90_put_att(chymrst%ncid, chymrst%varid(6),       &
                     'coordinates', "lat lon"))
!
!-----------------------------------------------------------------------
!     Exit define mode
!-----------------------------------------------------------------------
!
      call nio_check(nf90_enddef(chymrst%ncid))
!
!-----------------------------------------------------------------------
!     Fill coordinate variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_put_var(chymrst%ncid, chymrst%varid(1), chym_lon))
      call nio_check(nf90_put_var(chymrst%ncid, chymrst%varid(2), chym_lat))
!
!-----------------------------------------------------------------------
!     Sync file
!-----------------------------------------------------------------------
!
      call nio_check(nf90_sync(chymrst%ncid))
!
      irstep = 0
  end subroutine createfile_rst

  subroutine createnc1(hourstep)
    implicit none
    integer ora,giorno,mese,anno,yy,mm
    integer :: oldmese             ! = 01
    integer , intent(in) :: hourstep
    character(len=10) :: cfl
    character(len=256) :: mess
    logical :: first
    data first /.true./
    save first
    save mm,yy,oldmese

    call gmafromindex(time,ora,giorno,mese,anno)
    if ( first ) then
       mm = mese
       yy = anno
       oldmese = mese
       first = .false.
    end if
    if (mese /= oldmese .and. hourstep > 1) then
      mm = mm + 1
      if (mm >= 13) then
         mm =  1
           yy = yy + 1
      end if
      if (mm < 10) then
         write(cfl,'(i4,a,i1,a)') yy,'0',mm,'0100'
      else
         write(cfl,'(i4,i2,a)') yy,mm,'0100'
      end if
      call closefile(chymout%ncid)
      write (mess,'(15x,a,a)') 'Creating new output file:  '// &
         trim(tdnsim),'_'//trim(cfl)//'.nc'
      write (6,'(a)') mess(1:len_trim(mess))
      call createfile(trim(tdnsim)//'_'//trim(cfl)//'.nc',time)
    end if
    oldmese = mese
    return
  end subroutine createnc1

  subroutine createnc2(hourstep,itype)
    implicit none
    integer , intent(in) :: hourstep , itype
    integer ora,giorno,mese,anno
    integer :: old
    character(len=10) :: cfl
    character(len=256) :: mess
    logical :: first , donow
    data first /.true./
    save first
    save old

    rst_written = ' '
    call gmafromindex(time,ora,giorno,mese,anno)
    if ( first ) then
       if ( itype == 1 ) then
         old = anno
       else
         old = mese
       end if
       first = .false.
    end if

    if ( itype == 1 ) then
      donow = anno /= old
    else
      donow = mese /= old
    end if
    if ( donow .and. hourstep > 1 ) then
      ! The name is the date of the state in the file
      write(cfl,'(i0.4,i0.2,a)') anno,mese,'0100'
      write (mess,'(15x,a,a)') 'Creating new Restart file:  '// &
         trim(tdnsim),'_'//trim(cfl)//'_rst.nc'
      write (6,'(a)') mess(1:len_trim(mess))
      call createfile_rst(trim(tdnsim)//'_'//trim(cfl)//'_rst.nc',time)
      call add_timestep(chymrst%ncid,chymrst%varid(3),irstep)
      call write_dynvar(chymrst%ncid,chymrst%varid(4),port,irstep)
      call write_dynvar(chymrst%ncid,chymrst%varid(5),h2o,irstep)
      call write_dynvar(chymrst%ncid,chymrst%varid(6),hsl,irstep)
      call closefile(chymrst%ncid)
      rst_written = trim(tdnsim)//'_'//trim(cfl)//'_rst.nc'
      if ( itype == 1 ) then
        old = anno
      else
        old = mese
      end if
    end if
  end subroutine createnc2

  subroutine createnc3(hourstep)
    implicit none
    integer ora,giorno,mese,anno,yy,mm
    integer :: oldanno         ! = 01
    integer , intent(in) :: hourstep
    character(len=10) :: cfl
    character(len=256) :: mess
    logical :: first
    data first /.true./
    save first
    save mm,yy,oldanno

    call gmafromindex(time,ora,giorno,mese,anno)
    if ( first ) then
       mm = mese
       yy = anno
       oldanno = anno
       first = .false.
    end if
    if (anno /= oldanno .and. hourstep > 1) then
      yy = yy + 1
      write(cfl,'(i4,a)') yy-1,'000100'
      write (mess,'(15x,a,a)') 'Creating new Qmax file:  '// &
         trim(tdnsim),'_'//trim(cfl)//'_qmax.nc'
      write (6,'(a)') mess(1:len_trim(mess))
      call createfile_qmax(trim(tdnsim)//'_'//trim(cfl)//'_qmax.nc',time)
      call add_timestep(chymqmax%ncid,chymqmax%varid(3),iqstep)
      call write_dynvar(chymqmax%ncid,chymqmax%varid(4),port_qmaxs,iqstep)
      call closefile(chymqmax%ncid)
      port_qmaxs = 0
    end if
    oldanno = anno
    return
  end subroutine createnc3

  subroutine chym_inifile()
!
!-----------------------------------------------------------------------
!     Used module declarations
!-----------------------------------------------------------------------
!
      use netcdf
!
      implicit none
!
!-----------------------------------------------------------------------
!     Local variable declarations
!-----------------------------------------------------------------------
!
      integer :: ncid, pstep, varid, start(4), count(4)
!
!-----------------------------------------------------------------------
!     Open netCDF file
!-----------------------------------------------------------------------
!
      call nio_check(nf90_open(trim(tdnini), nf90_nowrite, ncid))
!
!-----------------------------------------------------------------------
!     Read variables
!-----------------------------------------------------------------------
!
      call nio_check(nf90_inq_varid(ncid, 'dis', varid))
      start = (/ 1, 1, 1, 1 /)
      count = (/ nlc, nbc, 1, 1 /)
      call nio_check(nf90_get_var(ncid, varid, port,                    &
                       start=start, count=count))
!
      call nio_check(nf90_inq_varid(ncid, 'h2o', varid))
      start = (/ 1, 1, 1, 1 /)
      count = (/ nlc, nbc, 1, 1 /)
      call nio_check(nf90_get_var(ncid, varid, h2o,                     &
                       start=start, count=count))
!
      ! hillslope store: absent in the restart files of older versions
      hsl = 0.0
      if ( nf90_inq_varid(ncid, 'hsl', varid) == nf90_noerr ) then
        call nio_check(nf90_get_var(ncid, varid, hsl,                   &
                         start=start, count=count))
      else if ( hillslope_k > 0.0 ) then
        write(6,'(a)') ' WARNING: no hillslope store in the restart '// &
             'file: it starts empty'
      end if
!
      call nio_check(nf90_inq_varid(ncid, 'time', varid))
      call nio_check(nf90_get_var(ncid, varid, pstep))
!
!-----------------------------------------------------------------------
!     Close file
!-----------------------------------------------------------------------
!

      end subroutine chym_inifile


      subroutine read_runoff(step)
      use netcdf
      integer, intent(in) :: step
      integer, save :: ncid, varid, oldyear=-2
      logical, save :: first = .true.
      integer, save :: stepminus = 0
      integer :: stepr
      character(len=256) filerunoff
      if (myid == 0) then
      stepr = step - stepminus
        if (.not. first .and. year == oldyear + 1) then
           call nio_check(nf90_close(ncid))
           first = .true.
           stepminus = step-1
           stepr = step - stepminus
        end if
        print*,"We are going to read step : ",stepr," of chym_runoff"
        if (first) then
          oldyear=year
          write(filerunoff,'(a,i4,a)') trim(tdninp)//'_',oldyear, &
              '.nc'
          print*,"we are opening file: ", trim(filerunoff)
          call nio_check(nf90_open(trim(filerunoff),                     &
             nf90_nowrite, ncid))
          if ( nf90_inq_varid(ncid, 'mrro', varid) /= nf90_noerr ) then
            call nio_check(nf90_inq_varid(ncid, 'ro',varid))
          end if
          first = .false.
        end if
        call nio_check(nf90_get_var(ncid, varid, chym_runoff(:,:),        &
           start = (/ 1, 1, stepr /), count = (/nlc , nbc, 1 /)))
        chym_runoff = chym_runoff*convfac
      end if

      call mpi_bcast(chym_runoff(1,1),nbc*nlc,MPI_REAL,0,mycomm,mpierr)

      end subroutine read_runoff

      ! Irrigation consumption of a month (m3/s per cell) from tdnirr; a
      ! year not in the file takes the same month of the nearest year.
      ! Root reads, all ranks get the field.
      subroutine read_irrigation(yr, mon)
      use netcdf
      integer, intent(in) :: yr, mon
      integer, save :: ncid = -1, varid, nt = 0, lastrec = -1
      integer, allocatable, save :: fyear(:), fmonth(:)
      integer :: k, rec, dimid, vid, best
      character(len=nf90_max_name) :: dname
      irr_dem = 0.0
      has_irr = ( len_trim(tdnirr) > 0 )
      if ( .not. has_irr ) return
      if ( myid == 0 ) then
        if ( ncid < 0 ) then
          call nio_check(nf90_open(trim(tdnirr), nf90_nowrite, ncid))
          call nio_check(nf90_inq_varid(ncid, 'irr', varid))
          call nio_check(nf90_inq_dimid(ncid, 'time', dimid))
          call nio_check(nf90_inquire_dimension(ncid, dimid, dname, nt))
          call nio_check(nf90_inq_dimid(ncid, 'lon', dimid))
          call nio_check(nf90_inquire_dimension(ncid, dimid, dname, k))
          if ( k /= nlc ) then
            print *, 'Irrigation file: lon size ', k, ' static file ', nlc
            call mpi_abort(mycomm, 1, mpierr)
          end if
          call nio_check(nf90_inq_dimid(ncid, 'lat', dimid))
          call nio_check(nf90_inquire_dimension(ncid, dimid, dname, k))
          if ( k /= nbc ) then
            print *, 'Irrigation file: lat size ', k, ' static file ', nbc
            call mpi_abort(mycomm, 1, mpierr)
          end if
          allocate(fyear(nt), fmonth(nt))
          call nio_check(nf90_inq_varid(ncid, 'year', vid))
          call nio_check(nf90_get_var(ncid, vid, fyear))
          call nio_check(nf90_inq_varid(ncid, 'month', vid))
          call nio_check(nf90_get_var(ncid, vid, fmonth))
          print *, 'Irrigation from ', trim(tdnirr), ': ', fyear(1), &
                   ' to ', fyear(nt), ', river share ', irrfrac
        end if
        rec = 0
        best = huge(1)
        do k = 1, nt
          if ( fmonth(k) == mon .and. abs(fyear(k)-yr) < best ) then
            best = abs(fyear(k)-yr)
            rec = k
          end if
        end do
        if ( rec == 0 ) then
          print *, 'Irrigation file: no month ', mon
          call mpi_abort(mycomm, 1, mpierr)
        end if
        if ( best > 0 .and. rec /= lastrec ) then
          print *, 'Irrigation of ', yr, mon, ' taken from ', fyear(rec)
        end if
        lastrec = rec
        call nio_check(nf90_get_var(ncid, varid, irr_dem, &
             start = [ 1, 1, rec ], count = [ nlc, nbc, 1 ]))
        where ( irr_dem < 0.0 .or. irr_dem > 1.0e10 ) irr_dem = 0.0
      end if
      call mpi_bcast(irr_dem(1,1), nbc*nlc, MPI_REAL, 0, mycomm, mpierr)
      end subroutine read_irrigation

      subroutine read_rec(ifile, key, value, pname)
      implicit none
!
!-----------------------------------------------------------------------
!     Imported variable declarations
!-----------------------------------------------------------------------
!
      character(len=*), intent(in) :: ifile, key
      character(len=*), intent(inout) :: pname
      real, intent(inout) :: value
!
!-----------------------------------------------------------------------
!     Local variable declarations
!-----------------------------------------------------------------------
!
      integer :: ios
!
!-----------------------------------------------------------------------
!     Open configuration file
!-----------------------------------------------------------------------
!
      open(lu, file=trim(ifile), access='sequential', form='formatted', &
           status='old', iostat=ios)
      if (ios /= 0) then
         write(*,*) '[error] -- file '//trim(ifile)//' not found!'
         stop
      endif
!
!-----------------------------------------------------------------------
!     Read and find the parameter
!-----------------------------------------------------------------------
!
      ios = 0
      do while (ios == 0)
        read(lu, fmt='(A90)', iostat=ios) pname
        if (index(pname, key) /= 0) then
          if (key(1:1) == 't' .or. key(1:1) == 'T') then
            read(lu, '(A90)') pname
            if (myid == 0) then
            write(*,*) 'Parameter: '//trim(key)//' = ', trim(pname)
            endif
          else
            read(lu, *) value
            if (myid == 0) then
            write(*,*) 'Parameter: '//trim(key)//' = ', value
            endif
          end if
          exit
        end if
      end do
!
!-----------------------------------------------------------------------
!     Close configuration file
!-----------------------------------------------------------------------
!
      close(lu, status='keep', iostat=ios)
      if (ios /= 0) then
        write(*,*) '[error] -- '//trim(ifile)//'is not closed!'
      endif
      end subroutine read_rec

      subroutine nio_check(status,nerr)
!
!-----------------------------------------------------------------------
!     Used module declarations
!-----------------------------------------------------------------------
!
      use netcdf
!
      implicit none
!
!-----------------------------------------------------------------------
!     Imported variable declarations
!-----------------------------------------------------------------------
!
      integer, intent(in) :: status
      integer,optional, intent(in) :: nerr

      if (status /= nf90_noerr) then
        print*, trim(nf90_strerror(status))
        if (present(nerr)) then
        print*, "ERRORRRR in NETCDF, err Number:",nerr
        else
        print*, "ERRORRRR in NETCDF, err Number: undefined"
        end if
        stop 2
      end if
!
      end subroutine nio_check

  subroutine closefile(ncid)
    use netcdf
    implicit none
    integer, intent(in) :: ncid
    call nio_check(nf90_close(ncid))
  end subroutine closefile

  ! Output time step: middle of the input step, and its bounds, in days
  subroutine add_timestep_bnds(ncid,time_varid,bnds_varid,istep)
    use netcdf
    implicit none
    integer, intent(in) :: ncid,time_varid,bnds_varid
    integer, intent(inout) :: istep
    double precision :: tb(2)
    istep = istep + 1
    tb = [ dble(istep-1), dble(istep) ] * dble(dstep) / 24.0D0
    call nio_check(nf90_put_var(ncid,time_varid,[0.5D0*(tb(1)+tb(2))], &
           [istep], [1]))
    call nio_check(nf90_put_var(ncid,bnds_varid,tb,[1,istep],[2,1]))
  end subroutine add_timestep_bnds

  ! Global attributes of the output files, in the style of CORDEX
  subroutine global_attributes(ncid)
    use netcdf
    implicit none
    integer, intent(in) :: ncid
    character(len=8) :: d
    character(len=10) :: t
    character(len=5) :: z
    character(len=32) :: now
    character(len=8) :: freq
    call date_and_time(d, t, z)
    write(now,'(a,"-",a,"-",a,"T",a,":",a,":",a,a)') d(1:4), d(5:6), &
          d(7:8), t(1:2), t(3:4), t(5:6), z(1:3)//':'//z(4:5)
    select case (dstep)
      case (1)
        freq = '1hr'
      case (3)
        freq = '3hr'
      case (6)
        freq = '6hr'
      case (24)
        freq = 'day'
      case default
        write(freq,'(i0,a)') dstep, 'hr'
    end select
    call put_text('Conventions', 'CF-1.8')
    call put_text('title', title)
    call put_text('institution', institution)
    call put_text('institute_id', institute_id)
    call put_text('contact', contact)
    call put_text('project_id', project_id)
    call put_text('CORDEX_domain', domain)
    call put_text('driving_model_id', driving_model_id)
    call put_text('driving_experiment_name', driving_experiment_name)
    call put_text('experiment_id', experiment_id)
    call put_text('model_id', 'CHyM-roff')
    call put_text('source', 'CHyM-roff river routing model, driven by '// &
                  'the runoff of '//trim(tdninp)//'_YYYY.nc')
    call put_text('references', references)
    call put_text('comment', comment)
    call put_text('frequency', freq)
    call put_text('product', 'output')
    call put_text('creation_date', now)
    call put_text('static_file', tdnstk)
    call put_text('reservoir_table', tdnres)
    call put_text('lake_table', tdnlak)
    call put_text('irrigation_file', tdnirr)
    if ( len_trim(tdnirr) > 0 ) &
      call nio_check(nf90_put_att(ncid, nf90_global, 'irrigation_river_share', &
                     irrfrac))
    call nio_check(nf90_put_att(ncid, nf90_global, 'runoff_conversion_factor', &
                   convfac))
    call nio_check(nf90_put_att(ncid, nf90_global, 'routing_steps_per_input_step', &
                   step))
    call nio_check(nf90_put_att(ncid, nf90_global, 'hillslope_k_days', &
                   hillslope_k))
    call put_text('history', trim(now)//' created by CHyM-roff')
    contains
      subroutine put_text(name, value)
        character(len=*), intent(in) :: name, value
        if ( len_trim(value) > 0 ) &
          call nio_check(nf90_put_att(ncid, nf90_global, name, trim(value)))
      end subroutine put_text
  end subroutine global_attributes

  subroutine add_timestep(ncid,time_varid,istep)
    use netcdf
    implicit none
    double precision , dimension(1) :: xtime
    integer, intent(in) :: ncid,time_varid
    integer, intent(inout) :: istep
    istep = istep + 1
    xtime(1) = dble(istep-1)*3600.0D0*dstep
    istart(1) = istep
    icount(1) = 1
    call nio_check(nf90_put_var(ncid,time_varid,xtime,istart(1:1), &
           icount(1:1)))
  end subroutine add_timestep

  subroutine write_dynvar_real(ncid,vname_id,rval,iistep)
    use netcdf
    implicit none
    integer , intent(in) :: vname_id,ncid,iistep
    real , dimension(:,:) , intent(in) :: rval
    istart(1) = 1
    istart(2) = 1
    istart(3) = iistep
    icount(1) = nlc
    icount(2) = nbc
    icount(3) = 1
    call nio_check(nf90_put_var(ncid,vname_id,rval,istart,icount))
  end subroutine write_dynvar_real

  subroutine write_dynvar_integer2(ncid,vname_id,ival,iistep)
    use netcdf
    implicit none
    integer , intent(in) :: vname_id,ncid,iistep
    integer(2) , dimension(:,:) , intent(in) :: ival
    istart(1) = 1
    istart(2) = 1
    istart(3) = iistep
    icount(1) = nlc
    icount(2) = nbc
    icount(3) = 1
    call nio_check(nf90_put_var(ncid,vname_id,ival,istart,icount))
  end subroutine write_dynvar_integer2

  subroutine write_dynvar_integer4(ncid,vname_id,ival,iistep)
    use netcdf
    implicit none
    integer , intent(in) :: vname_id,ncid,iistep
    integer(4) , dimension(:,:) , intent(in) :: ival
    istart(1) = 1
    istart(2) = 1
    istart(3) = iistep
    icount(1) = nlc
    icount(2) = nbc
    icount(3) = 1
    call nio_check(nf90_put_var(ncid,vname_id,ival,istart,icount))
  end subroutine write_dynvar_integer4

  ! Merge river mouths closer than mouthsep (km) into outlets (collectors).
  ! The largest mouths become collectors first; prescribed outlets (Nile,
  ! Dardanelles, Kerch) always do. Every other mouth sends its water to the
  ! nearest collector, which is less than mouthsep away by construction.
  ! The ocean coupler sees only the collectors, all at least mouthsep apart,
  ! so RegESM's isolated-point river detection keeps every one of them.
  subroutine aggregate_mouths(nout)
    implicit none
    integer, intent(out) :: nout
    integer :: nm, n, k, l, i, j, nbest
    integer, allocatable :: mi(:), mj(:), ord(:), col(:), tgt(:)
    real, allocatable :: w(:), key(:)
    logical, allocatable :: forced(:), done(:)
    real :: d, dbest

    nm = count(chym_lsm > 0.0)
    colx = 0
    coly = 0
    nout = 0
    if ( nm == 0 ) return
    allocate(mi(nm), mj(nm), w(nm), key(nm), forced(nm), done(nm))
    allocate(ord(nm), col(nm), tgt(nm))
    n = 0
    do j = 1, nbc
      do i = 1, nlc
        if ( chym_lsm(i,j) > 0.0 ) then
          n = n + 1
          mi(n) = i
          mj(n) = j
          w(n) = chym_lsm(i,j)
          forced(n) = is_prescribed(i,j)
        end if
      end do
    end do
    ! Processing order: prescribed outlets, then decreasing weight
    key = w
    where ( forced ) key = huge(1.0)
    done = .false.
    do k = 1, nm
      n = maxloc(key, dim=1, mask=.not. done)
      ord(k) = n
      done(n) = .true.
    end do
    ! Greedy selection of the collectors
    nout = 0
    do k = 1, nm
      n = ord(k)
      if ( .not. forced(n) ) then
        dbest = huge(1.0)
        do l = 1, nout
          d = geodistance(chym_lat(mi(n),mj(n)),chym_lon(mi(n),mj(n)), &
                chym_lat(mi(col(l)),mj(col(l))),chym_lon(mi(col(l)),mj(col(l))))
          dbest = min(dbest, d)
          if ( dbest <= mouthsep*1000.0 ) exit
        end do
        if ( dbest <= mouthsep*1000.0 ) cycle
      end if
      nout = nout + 1
      col(nout) = n
    end do
    ! Assign every mouth to its nearest collector
    do n = 1, nm
      dbest = huge(1.0)
      nbest = 1
      do l = 1, nout
        d = geodistance(chym_lat(mi(n),mj(n)),chym_lon(mi(n),mj(n)), &
              chym_lat(mi(col(l)),mj(col(l))),chym_lon(mi(col(l)),mj(col(l))))
        if ( d < dbest ) then
          dbest = d
          nbest = l
        end if
      end do
      tgt(n) = col(nbest)
    end do
    ! Mouths that are collectors map onto themselves (also the forced ones)
    do l = 1, nout
      tgt(col(l)) = col(l)
    end do
    ! New outlet map: weight of a collector = sum of its members' weights
    chym_lsm = 0.0
    do n = 1, nm
      colx(mi(n),mj(n)) = mi(tgt(n))
      coly(mi(n),mj(n)) = mj(tgt(n))
      chym_lsm(mi(tgt(n)),mj(tgt(n))) = chym_lsm(mi(tgt(n)),mj(tgt(n))) + w(n)
    end do
    if ( myid == 0 ) then
      write(6,'(1x,a,i6,a,i6,a,f6.1,a)') 'CHYM - ', nm, &
        ' river mouth cells aggregated into ', nout, &
        ' outlets (minimum separation ', mouthsep, ' km)'
    end if
    deallocate(mi, mj, w, key, forced, done, ord, col, tgt)
  end subroutine aggregate_mouths

  logical function is_prescribed(i,j)
    implicit none
    integer, intent(in) :: i, j
    is_prescribed = .false.
#ifdef NILE
    if ( i == idam_sea .and. j == jdam_sea ) is_prescribed = .true.
    if ( i == iros_sea .and. j == jros_sea ) is_prescribed = .true.
#endif
  end function is_prescribed

  real function geodistance(latt1,lonn1,latt2,lonn2)
    implicit none
    real, parameter :: rad = 6371000.0
    real, parameter :: dpi = 6.2831855
    real latt1,lonn1,latt2,lonn2,lt1,lt2,ln1,ln2,x,y
    lt1=latt1*dpi/360.
    lt2=latt2*dpi/360.
    ln1=lonn1*dpi/360.
    ln2=lonn2*dpi/360.
    if (abs(latt1-latt2).lt.0.2.and.abs(lonn1-lonn2).lt.0.2) then
        x=(rad*cos(lt1)*(ln1-ln2))*(rad*cos(lt2)*(ln1-ln2))
        y=(rad*(lt1-lt2))**2
        geodistance=sqrt(x+y)
    else
       x=sin(lt1)*sin(lt2)+cos(lt1)*cos(lt2)*cos((ln1)-(ln2))
       if (x.gt.1) x=1.0
       geodistance=acos(x)*rad
     endif
    if (geodistance.lt.0.1) geodistance=0.1
    return
  end function geodistance

end module mod_io
