!::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
!
!    This file is part of ICTP CHyM.
!
!    ICTP CHyM is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published
!    by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    ICTP CHyM is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with ICTP CHyM.  If not, see <http://www.gnu.org/licenses/>.
!
!::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

module mod_iface

  use mod_param
  use mod_io
  use mod_model
  use mod_mpimess
  use mod_varandtypes
  use mod_time
  use mod_reservoir

  implicit none
  private

  public chym_init
  public chym_run
  public chym_close

  contains

    subroutine chym_init()
      implicit none
      real(8) :: resadd, resdel
      integer :: i, i1, j1
      integer :: displacem
      integer :: is,js,ks
      character(len=256) :: namelistfile
      character(len=10) :: tsdate

      call getarg(1, namelistfile)

      call read_config(trim(namelistfile))

      call read_init()

      if (.not. allocated(chym_runoff)) allocate(chym_runoff(nlc,       &
       nbc))

      i1 = nlc
      j1 = (nbc/nproc)+4
      iy = nbc
      jx = nlc

      call set_nproc
      call setup_model_indexes
      if (allocated(port_sub)) deallocate(port_sub)
      allocate (port_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      if (allocated(pmean_sub)) deallocate(pmean_sub)
      allocate (pmean_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      pmean_sub = 0.
      if (allocated(wkm1_sub)) deallocate(wkm1_sub)
      allocate (wkm1_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      if (allocated(h2o_sub)) deallocate(h2o_sub)
      allocate (h2o_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      if (allocated(hsl_sub)) deallocate(hsl_sub)
      allocate (hsl_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      hsl_sub = 0.
      if (allocated(bwet_sub)) deallocate(bwet_sub)
      allocate (bwet_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      if (allocated(seaq_sub)) deallocate(seaq_sub)
      allocate (seaq_sub(jde1gb:jde2gb,ide1gb:ide2gb))
      port_sub = 0.
      wkm1_sub = 0.
      h2o_sub = 0.
      bwet_sub = 0.
      seaq_sub = 0.
      allocate(cartesian_np(nproc), cartesian_dis(nproc))
      allocate(cartesian_npoint(nproc), cartesian_displ(nproc))
      if (myid == 0) then
        allocate(ide1p(nproc), ide2p(nproc), jde1p(nproc), jde2p(nproc))
        allocate(iypp(nproc) , jxpp(nproc))
        allocate(ide1gbp(nproc), ide2gbp(nproc), jde1gbp(nproc),        &
           jde2gbp(nproc))
        allocate(iypgbp(nproc) , jxpgbp(nproc))
      else
        allocate(ide1p(1), ide2p(1), jde1p(1), jde2p(1))
        allocate(iypp(1) , jxpp(1))
        allocate(ide1gbp(1), ide2gbp(1), jde1gbp(1),        &
           jde2gbp(1))
        allocate(iypgbp(1) , jxpgbp(1))
      end if
      call mpi_reduce(nngb, nngbp, 1, mpi_integer, mpi_sum, 0, mycomm,  &
        mpierr)
      if (myid  == 0) then
        allocate(port1d(nngbp),bwet1d(nngbp),h2o1d(nngbp),wkm11d(nngbp))
        allocate(hsl1d(nngbp))
        hsl1d=0.
        port1d=0.
        wkm11d=0.
        bwet1d=0.
        h2o1d=0.
      end if
      call mpi_gather(iyp,1,mpi_integer,                                &
                       iypp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jxp,1,mpi_integer,                                &
                       jxpp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(ide1,1,mpi_integer,                               &
                       ide1p,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(ide2,1,mpi_integer,                               &
                       ide2p,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jde1,1,mpi_integer,                               &
                       jde1p,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jde2,1,mpi_integer,                               &
                       jde2p,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(ide1gb,1,mpi_integer,                             &
                       ide1gbp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(ide2gb,1,mpi_integer,                             &
                       ide2gbp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jde1gb,1,mpi_integer,                             &
                       jde1gbp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jde2gb,1,mpi_integer,                             &
                       jde2gbp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jde2gb,1,mpi_integer,                             &
                       jde2gbp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(iypgb,1,mpi_integer,                              &
                       iypgbp,1,mpi_integer,0,mycomm,mpierr)
      call mpi_gather(jxpgb,1,mpi_integer,                              &
                       jxpgbp,1,mpi_integer,0,mycomm,mpierr)
      allocate(h2osub1d(iypgb*jxpgb))
      allocate(portsub1d(iypgb*jxpgb))
      allocate(bwetsub1d(iypgb*jxpgb))
      allocate(wkm1sub1d(iypgb*jxpgb))
      allocate(portsub1d_n(iyp*jxp))
      allocate(h2osub1d_n(iyp*jxp))
      allocate(bwetsub1d_n(iyp*jxp))
      allocate(wkm1sub1d_n(iyp*jxp))
      allocate(seaqsub1d_n(iyp*jxp))
      allocate(pmeansub1d_n(iyp*jxp), pmean1d_n(jx*iy), pmean(nlc,nbc))
      allocate(hslsub1d(iypgb*jxpgb), hslsub1d_n(iyp*jxp), hsl1d_n(jx*iy))
      hslsub1d = 0.
      hslsub1d_n = 0.
      hsl1d_n = 0.
      pmeansub1d_n = 0.
      pmean1d_n = 0.
      pmean = 0.
      allocate(seaq1d_n(jx*iy))
      seaqsub1d_n = 0.
      seaq1d_n = 0.
      allocate(port1d_n(jx*iy))
      allocate(h2o1d_n(jx*iy))
      allocate(bwet1d_n(jx*iy))
      allocate(wkm11d_n(jx*iy))
      h2osub1d=0.
      portsub1d=0.
      bwetsub1d=0.
      wkm1sub1d=0.
      portsub1d_n=0.
      h2osub1d_n=0.
      bwetsub1d_n=0.
      wkm1sub1d_n=0.
      port1d_n=0.
      h2o1d_n=0.
      bwet1d_n=0.
      wkm11d_n=0.

      if (myid == 0) then
         cartesian_dis(1) = 0
         cartesian_displ(1) = 0
         do i = 1,nproc
           cartesian_np(i) = iypp(i)*jxpp(i)
           cartesian_npoint(i) = iypgbp(i)*jxpgbp(i)
           if (i == nproc) exit
           cartesian_dis(i+1) = cartesian_dis(i) + cartesian_np(i)
           cartesian_displ(i+1) = cartesian_displ(i) +                  &
             cartesian_npoint(i)
         end do
      end if
      call mpi_bcast(cartesian_np,nproc,mpi_integer,0,mycomm,mpierr)
      call mpi_bcast(cartesian_dis,nproc,mpi_integer,0,mycomm,mpierr)
      if (isread.eq.1) then
        if (myid == 0) then
          displacem = 0
          cartesian_dis(1) = 0
          cartesian_displ(1) = 0
          do i = 1,nproc
            call mypack_real_grid(h2o,h2o1d,ide1gbp(i),ide2gbp(i),      &
                             jde1gbp(i),jde2gbp(i),displacem)
            call mypack_real_grid(port,port1d,ide1gbp(i),ide2gbp(i),    &
                             jde1gbp(i),jde2gbp(i),displacem)
            call mypack_real_grid(hsl,hsl1d,ide1gbp(i),ide2gbp(i),      &
                             jde1gbp(i),jde2gbp(i),displacem)
            displacem = displacem + iypgbp(i)*jxpgbp(i)
            cartesian_np(i) = iypp(i)*jxpp(i)
            cartesian_npoint(i) = iypgbp(i)*jxpgbp(i)
            if (i == nproc) exit
            cartesian_dis(i+1) = cartesian_dis(i) + cartesian_np(i)
            cartesian_displ(i+1) = cartesian_displ(i) +                 &
                cartesian_npoint(i)
          end do
        end if
        call mpi_scatterv(h2o1d, cartesian_npoint, cartesian_displ,     &
           mpi_real,h2osub1d,iypgb*jxpgb, mpi_real, 0, mycomm, mpierr)
        call mpi_scatterv(port1d, cartesian_npoint, cartesian_displ,    &
           mpi_real,portsub1d,iypgb*jxpgb, mpi_real, 0, mycomm, mpierr)
        call mpi_scatterv(hsl1d, cartesian_npoint, cartesian_displ,     &
           mpi_real,hslsub1d,iypgb*jxpgb, mpi_real, 0, mycomm, mpierr)
        call myunpack_real_grid(hslsub1d,hsl_sub,ide1gb,ide2gb,jde1gb,   &
            jde2gb)
        call myunpack_real_grid(h2osub1d,h2o_sub,ide1gb,ide2gb,jde1gb,   &
            jde2gb)
        call myunpack_real_grid(portsub1d,port_sub,ide1gb,ide2gb,jde1gb, &
            jde2gb)
      endif
      call MPI_BARRIER(mycomm,mpierr)

      ! Reservoirs and lakes: locate the dams and lakes, fill the active
      ! ones found empty (cold start, or a restart written without them),
      ! set the first release. The root global h2o gets the same filling so that
      ! the storage used by the budget is consistent.
      call res_init(tdnres, tdnlak, sdate/1000000)
      if ( nres > 0 ) then
        resadd = res_fill(h2o_sub, jde1gb, jde2gb, ide1gb, ide2gb, resfill)
        if (myid == 0) then
          resadd = res_fill(h2o, 1, nlc, 1, nbc, resfill)
          if ( resadd > 0.0d0 ) write(6,'(1x,a,f10.3,a)') &
            'CHYM - Reservoirs and lakes initially filled with ', resadd*1.0d-9, &
            ' km3 (not counted in the budget)'
        end if
        if ( isread == 1 ) then
          call res_rst_read(trim(tdnini))
          ! state of a later date: empty the dams not built yet
          resdel = res_unbuilt(h2o, port, h2o_sub, port_sub, &
                               jde1gb, jde2gb, ide1gb, ide2gb)
          if ( myid == 0 .and. resdel > 0.0d0 ) write(6,'(1x,a,f10.3,a)') &
            'CHYM - Dams not yet built emptied of ', resdel*1.0d-9, &
            ' km3 (not counted in the budget)'
        end if
        call res_start(h2o_sub, jde1gb, jde2gb, ide1gb, ide2gb)
      end if

      if (myid == 0) then
        time=sdate
        write(tsdate,'(i0.10)') sdate
        call gmafromindex(time,hour,day,month,year)
        write(filename,'(a,a)') trim(tdnsim)//'_',trim(tsdate)// &
            '.nc'
        write(filenamerst,'(a,a)') trim(tdnsim)//'_',trim(tsdate)// &
            '_rst.nc'
        write(filenameqmax,'(a,a)') trim(tdnsim)//'_',trim(tsdate)// &
            '_qmax.nc'
        print*,"Create output file"
        call createfile(trim(filename),time)
        print*,"End creation output file"

      end if
      do js=2,nbc-1
         do is=2,nlc-1
            do ks=1,4
            if (fmap(is,js)==ks .and. fmap(is+ir(ks),js+jr(ks))==ks+4) then
              fmap(is,js) = 0
              fmap(is+ir(ks),js+jr(ks)) = 0
            end if
            end do
         end do
      end do
    end subroutine chym_init


    subroutine chym_run
      implicit none
!
!-----------------------------------------------------------------------
!     Local variable declarations
!-----------------------------------------------------------------------
!
      integer :: t,i,j
      integer :: iv,k
      integer :: ii, jj, idir
      real(8) :: qloc(8), qtot(8), store0, store1, dtin
      integer :: irrmon = -1
      character(len=80) :: string, now
      integer :: lunres = 0

      hourstep = 0
      chym_runoff = 0.0
      if (myid == 0) store0 = routed_storage( )
      if (myid == 0 .and. nres > 0) then
        open(newunit=lunres, file=trim(tdnsim)//'_reservoirs.txt', &
             status='replace', action='write')
        write(lunres,'(a)') '# date name storage_km3 inflow_m3s '// &
          'outflow_m3s losses_m3s mean_inflow_m3s k'
      end if

      do while (time <= edate)

        hourstep = hourstep + dstep
        if (myid == 0 ) then

          call createnc1(hourstep)
          write (string,'(15x,a,i8,a,i10)')                               &
              'CHyM integration step number ',&
              hourstep,': ',time
          write (6,'(a)') string(1:len_trim(string))
          call gmafromindex(time,hour,day,month,year)
          call dataorafromday (hour,day,month,year,now)
        end if
        call read_runoff(hourstep/dstep+inirun)
        do j=1,nbc
          do i=1,nlc
            ! Transform in m/s from the requested mm/s in the input.
            chym_runoff(i,j) = chym_runoff(i,j) * 0.001
            if (chym_runoff(i,j) < 0.0 ) then
              chym_runoff(i,j) = 0.0
            end if
            ! Assume this is missing value
            if ( chym_runoff(i,j) > 1.0 ) then
              chym_runoff(i,j) = 0.0
            end if
          enddo
        enddo
        if (myid == 0 ) then
          do t=1,dstep
            time=increasetime(time)
          end do
        end if
        call mpi_bcast(time,nproc,mpi_integer,0,mycomm,mpierr)
        call gmafromindex(time,hour,day,month,year)
        call dataorafromday (hour,day,month,year,now)
        ! irrigation of the month of this step (same date on all ranks)
        if ( month /= irrmon ) then
          call read_irrigation(year, month)
          irrmon = month
        end if

        deltat = (3600.0*dstep)/real(step)
        seaq_sub = 0.0
        qin = 0.0d0
        qsea = 0.0d0
        qout = 0.0d0
        qsink = 0.0d0
        qirr = 0.0d0
        qiru = 0.0d0
        qmin = 0.0d0
        qres = 0.0d0
        pmean_sub = 0.0
        do i = 1, step
          wkm1_sub=0.0
          call chymmodel(chym_runoff,month,day)
          pmean_sub = pmean_sub + port_sub
        enddo
        ! mean discharge over the input step, for the output
        pmean_sub = pmean_sub / real(step)
        dtin = 3600.0d0*dstep
        call res_daily(h2o_sub, jde1gb, jde2gb, ide1gb, ide2gb, dtin, &
                       year, month, day)
        iv = 1
        do i=ide1,ide2
          do j=jde1,jde2
            portsub1d_n(iv)=port_sub(j,i)
            h2osub1d_n(iv)=h2o_sub(j,i)
            seaqsub1d_n(iv)=seaq_sub(j,i)
            pmeansub1d_n(iv)=pmean_sub(j,i)
            hslsub1d_n(iv)=hsl_sub(j,i)
            iv = iv+1
          end do
        end do
        qloc = [ qin, qsea, qout, qsink, qirr, qmin, qres, qiru ]
        call mpi_reduce(qloc, qtot, 8, MPI_DOUBLE_PRECISION, MPI_SUM, &
                        0, mycomm, mpierr)
        iv = cartesian_np(myid+1)
        call mpi_gatherv(seaqsub1d_n,iv,MPI_REAL,seaq1d_n,  &
                cartesian_np, cartesian_dis,                &
                MPI_REAL,0,cartesian_communicator, mpierr)
        call mpi_gatherv(portsub1d_n,iv,MPI_REAL,port1d_n,  &
                cartesian_np, cartesian_dis,                &
                MPI_REAL,0,cartesian_communicator, mpierr)
        call mpi_gatherv(pmeansub1d_n,iv,MPI_REAL,pmean1d_n, &
                cartesian_np, cartesian_dis,                &
                MPI_REAL,0,cartesian_communicator, mpierr)
        call mpi_gatherv(hslsub1d_n,iv,MPI_REAL,hsl1d_n,    &
                cartesian_np, cartesian_dis,                &
                MPI_REAL,0,cartesian_communicator, mpierr)
        call mpi_gatherv(h2osub1d_n,iv,MPI_REAL,h2o1d_n,    &
                cartesian_np, cartesian_dis,                &
                MPI_REAL,0,cartesian_communicator, mpierr)
        if (myid == 0) then
          iv = 1
          do k=1,nproc
            do i=ide1p(k),ide2p(k)
              do j=jde1p(k),jde2p(k)
                port(j,i) = port1d_n(iv)
                pmean(j,i) = pmean1d_n(iv)
                h2o(j,i) = h2o1d_n(iv)
                hsl(j,i) = hsl1d_n(iv)
                seaq(j,i) = seaq1d_n(iv)
                iv = iv + 1
              end do
            end do
          end do
          ! Mean discharge into the sea at the outlets over this input step
          ! (m3/s), mouths aggregated as in CHyM_cpl
          dtin = 3600.0d0*dstep
          dis_sea = 0.0
          do j = 2, nbc-1
            do i = 2, nlc-1
              if ( seaq(i,j) > 0.0 ) then
                idir = fmap(i,j)
                ii = i+ir(idir)
                jj = j+jr(idir)
                dis_sea(colx(ii,jj),coly(ii,jj)) = &
                  dis_sea(colx(ii,jj),coly(ii,jj)) + real(seaq(i,j)/dtin)
              end if
            end do
          end do
#ifdef NILE
          write(6,'(1x,a,f16.2)') &
            'CHYM - Routed water replaced at Nile outlets:', &
            dis_sea(idam_sea,jdam_sea) + dis_sea(iros_sea,jros_sea)
          dis_sea(idam_sea,jdam_sea) = 0.5*mval(nile_fresh_flux,month,day)
          dis_sea(iros_sea,jros_sea) = 0.5*mval(nile_fresh_flux,month,day)
#endif
          ! Water budget of the routing over the input step, in m3/s.
          ! residual = in + created - (sea + out + sinks + irrigation) - dS/dt
          store1 = routed_storage( )
          write(6,'(1x,a)') 'CHYM - Budget (m3/s):   runoff_in    to_sea'// &
            '   out_catch     sinks  irrigat.   created     dS/dt  residual'// &
            ' reservoir irr_unmet'
          write(6,'(1x,a,10f10.1)') 'CHYM - Budget        : ', &
            qtot(1)/dtin, qtot(2)/dtin, qtot(3)/dtin, qtot(4)/dtin, &
            qtot(5)/dtin, qtot(6)/dtin, (store1-store0)/dtin, &
            (qtot(1)+qtot(6)-qtot(2)-qtot(3)-qtot(4)-qtot(5)-qtot(7) - &
             (store1-store0))/dtin, qtot(7)/dtin, qtot(8)/dtin
          write(6,'(1x,a,f12.1,a,f12.1)') 'CHYM - Discharge to sea (m3/s):', &
            sum(real(dis_sea,8)), '   of which routed:', qtot(2)/dtin
          store0 = store1
        end if
        call res_report(lunres, trim(now), dtin)
!
!-----------------------------------------------------------------------
!     Write to restart file
!-----------------------------------------------------------------------
!
        if (myid == 0 ) then
          if (iorstfreq /= 0) then
            call createnc2(hourstep,iorstfreq)
            ! the state of the release rule of the dams
            if ( len_trim(rst_written) > 0 ) &
              call res_rst_write(trim(rst_written))
          end if
        end if
!-----------------------------------------------------------------------
!     Write output to file
!-----------------------------------------------------------------------
!
        if (myid == 0 ) then
          ! Mean over the input step (the restart keeps the state, port)
          port_out = pmean
          call add_timestep_bnds(chymout%ncid,chymout%varid(3), &
                                 chymout%varid(8),iostep)
          ! missing outside the river network
          call write_dynvar(chymout%ncid,chymout%varid(4), &
                            merge(port_out,fillvalue,chym_mask == 2), &
                            iostep)
          call write_dynvar(chymout%ncid,chymout%varid(6),dis_sea, &
                            iostep)
#ifdef RUNOFF
          ! Discharge at each outlet spread over its sea cell (m/s):
          ! conservative, area-weighted remapping keeps the total
          roff_out = dis_sea/(chym_area*1.0e6)
          call write_dynvar(chymout%ncid,chymout%varid(5),roff_out, &
                            iostep)
#endif
          do j=2,nbc-1
            do i=2,nlc-1
              if (port_qmaxs(i,j) < port_out(i,j)) then
                port_qmaxs(i,j) = port_out(i,j)
              end if
            end do
          end do
          call createnc3(hourstep)
        end if

      end do ! edate reached

    end subroutine chym_run

    ! Water stored in the routed cells, hillslope stores included (root
    ! rank, global arrays)
    real(8) function routed_storage( ) result(st)
      implicit none
      integer :: i, j, idir
      st = 0.0d0
      do j = 1, nbc
        do i = 1, nlc
          idir = fmap(i,j)
          if ( luse(i,j) /= ocean .and. idir >= 1 .and. idir <= 8 ) then
            st = st + real(h2o(i,j),8) + real(hsl(i,j),8)
          end if
        end do
      end do
    end function routed_storage

    subroutine chym_close
        implicit none
        if (myid == 0) then
          write (6,'(/12x,a)') 'Closing all files'
          call closefile(chymout%ncid)
          write (6,'(/12x,a)') 'Simulation completed!'
        end if
        call mpi_barrier(mycomm,mpierr)
        call mpi_finalize(mpierr)
    end subroutine

end module mod_iface
