      include '../src/uel_pegel.for'

!     Single-element tangent checks: nine formulations x five states.
!     Compile from dev using the same Intel/MKL setup as test_pegel.for:
!       ifort /Qmkl -o pegel_suite test_pegel_suite.for
!       .\pegel_suite
!     BC here means prescribed nodal values, not a solved FE problem.

      program pegel_tangent_suite
      use global_parameters, only: wp, zero, one
      use error_logging, only: msg
      use, intrinsic :: ieee_arithmetic
      implicit none

      integer, parameter :: nelem=9, nbc=5
      integer, parameter :: types(nelem)=[1,2,5,3,6,4,2,6,4]
      integer, parameter :: fbars(nelem)=[0,0,0,0,0,0,1,1,1]
      character(len=20), parameter :: enames(nelem)=
     & [character(len=20) :: 'TET4','HEX8','TRI3_PE','TRI3_AX',
     & 'QUAD4_PE','QUAD4_AX','HEX8_Fbar','QUAD4_PE_Fbar',
     & 'QUAD4_AX_Fbar']
      character(len=28), parameter :: bnames(nbc)=
     & [character(len=28) :: 'reference_uniform',
     & 'homogeneous_expansion','deviatoric_shear',
     & 'deformed_solvent_gradient','deformed_all_gradients']
      character(len=8), parameter :: fields(4)=
     & [character(len=8) :: 'u','mu','omega1','omega2']
!     Perturbation factors selected from the temporary sweep.
      real(wp), parameter :: etaU=1.0e-8_wp, etaP=1.0e-5_wp
      real(wp), parameter :: elemLen=1.0e-3_wp, dt=60.0_wp
      logical, parameter :: dumpEntries=.false.

      integer :: ie, ib, us, ub, ue, ud, countOK, nz
      integer :: badcol, nsuccess, nfailed
      real(wp) :: qnan, rel, absfro, maxabs, groups(4)
      real(wp) :: worst(4), wholeWorst
      real(wp) :: maxBlock, maxBlockWorst
      character(len=24) :: status, phase

      qnan=ieee_value(zero,ieee_quiet_nan)
      call msg%initialize(stderr=99,errfile='pegel_suite.log')
      open(newunit=us,file='pegel_suite_cases.csv',
     &     status='replace')
      open(newunit=ub,file='pegel_suite_blocks.csv',
     &     status='replace')
      open(newunit=ue,file='pegel_suite_elements.csv',
     &     status='replace')
      ud=0
      if (dumpEntries) then
        open(newunit=ud,file='pegel_suite_entries.csv',
     &       status='replace')
        write(ud,'(A)') 'element,bc,row,column,analytical,fd,'//
     &                 'absolute_error'
      end if
      write(us,'(A)') 'element,bc,jtype,fbar,status,phase,'//
     & 'bad_column,eta,displacement_eta,dt,relative_frobenius,'//
     & 'absolute_frobenius,'//
     & 'max_absolute_entry,max_relative_block,max_E_uu,'//
     & 'max_E_uq,max_E_qu,max_E_qq,zero_analytical_blocks'
      write(ub,'(A)') 'element,bc,row_field,column_field,'//
     & 'analytical_norm,fd_norm,difference_norm,relative_error,'//
     & 'zero_analytical_block'
      write(ue,'(A)') 'element,completed_cases,failed_cases,'//
     & 'max_relative_frobenius,max_relative_block,max_E_uu,'//
     & 'max_E_uq,max_E_qu,max_E_qq'
      nsuccess=0
      nfailed=0
      do ie=1,nelem
        countOK=0
        worst=zero
        wholeWorst=zero
        maxBlockWorst=zero
        do ib=1,nbc
          call run_case(ie,ib,rel,absfro,maxabs,groups,
     &                  maxBlock,nz,status,phase,badcol)
          write(us,'(*(g0,:,","))') trim(enames(ie)),
     &      trim(bnames(ib)),types(ie),fbars(ie),trim(status),
     &      trim(phase),badcol,etaP,etaU,dt,rel,
     &      absfro,maxabs,maxBlock,groups,nz
          flush(us)
          if (status .eq. 'evaluated') then
            countOK=countOK+1
            nsuccess=nsuccess+1
            worst=max(worst,groups)
            wholeWorst=max(wholeWorst,rel)
            maxBlockWorst=max(maxBlockWorst,maxBlock)
            write(*,'(A,1X,A,1X,A,ES12.4)') trim(enames(ie)),
     &          trim(bnames(ib)),'max block error = ',maxBlock
          else
            nfailed=nfailed+1
            write(*,'(A,1X,A,1X,A,1X,A,1X,I0)')
     &        trim(enames(ie)),trim(bnames(ib)),trim(status),
     &        trim(phase),badcol
          end if
        end do
        if (countOK .eq. 0) then
          worst=qnan
          wholeWorst=qnan
          maxBlockWorst=qnan
        end if
        write(ue,'(*(g0,:,","))') trim(enames(ie)),countOK,
     &    nbc-countOK,wholeWorst,maxBlockWorst,worst
        flush(ue)
      end do
      close(us)
      close(ub)
      close(ue)
      if (dumpEntries) close(ud)
      close(99)
      write(*,'(A,I0,A,I0)') 'Evaluated: ',nsuccess,
     &                       '; failed: ',nfailed
      write(*,'(A)') 'Evaluated means finite output, not a passed test.'
      if (nfailed .gt. 0) stop 1

      contains

      subroutine run_case(ie,ib,rel,absfro,maxabs,groups,
     &                    maxBlock,nzero,status,phase,badcol)
      use post_processing, only: globalPostVars
      implicit none
      integer, intent(in) :: ie,ib
      real(wp), intent(out) :: rel,absfro,maxabs,groups(4)
      real(wp), intent(out) :: maxBlock
      integer, intent(out) :: nzero,badcol
      character(len=*), intent(out) :: status,phase
      integer :: nd,nn,ni,ns,ndof,nper,nsvars,npv
      integer :: i,j,a,b,cat,nr,nc,it,idx
      integer, allocatable :: rowids(:),colids(:)
      real(wp) :: props(25),mu0,omega0(2),RT,Cw0
      real(wp) :: x,y,z,ux,uy,uz,lam,h
      real(wp) :: na,nf,ne,eb
      real(wp), allocatable :: coords(:,:),u(:),uold(:)
      real(wp), allocatable :: trial(:),svold(:)
      real(wp), allocatable :: rhs(:,:),rp(:,:),rm(:,:)
      real(wp), allocatable :: ka(:,:),kfd(:,:),work(:,:)
      real(wp), allocatable :: ba(:,:),bf(:,:),diff(:,:)
      logical :: ok

      rel=qnan
      absfro=qnan
      maxabs=qnan
      maxBlock=qnan
      groups=qnan
      nzero=0
      badcol=0
      status='not_evaluated'
      phase='baseline'
      select case(types(ie))
      case(1)
        nd=3
        nn=4
        ni=1
        ns=6
      case(2)
        nd=3
        nn=8
        ni=8
        ns=6
      case(3,5)
        nd=2
        nn=3
        ni=3
        ns=3
        if (types(ie) .eq. 3) ns=4
      case(4,6)
        nd=2
        nn=4
        ni=4
        ns=3
        if (types(ie) .eq. 4) ns=4
      end select
      nper=nd+3
      ndof=nn*nper
      nsvars=4*ni
      npv=2*ns+4
      allocate(coords(nd,nn),u(ndof),uold(ndof),trial(ndof),
     & svold(nsvars),rhs(ndof,1),rp(ndof,1),
     & rm(ndof,1),ka(ndof,ndof),kfd(ndof,ndof),
     & work(ndof,ndof),rowids(ndof),colids(ndof))

!     Match test_pegel.for material values, including its phi0=0.31.
!     This is a derivative check, not the revised example calibration.
      props=[8.3145_wp,96485.0_wp,298.0_wp,0.31_wp,
     & 1100.0_wp,48.0e3_wp,2.4e6_wp,zero,460.0_wp,
     & 8.928e-3_wp,one,zero,1.8e-5_wp,0.485_wp,5.0e-9_wp,
     & 340.0_wp,zero,2.38e-6_wp,one,5.0e-10_wp,
     & 800.0_wp,zero,2.24e-6_wp,-one,5.0e-10_wp]
      RT=props(1)*props(3)
      Cw0=(one-props(4))/props(13)
      mu0=RT*(props(4)+log(one-props(4))+
     &        props(14)*props(4)**2)
     &        -RT/Cw0*(props(16)+props(21))
      omega0=RT*log([props(16),props(21)]/Cw0)

      coords=zero
      if (nd .eq. 3 .and. nn .eq. 4) then
        coords(1,2)=one
        coords(2,3)=one
        coords(3,4)=one
      else if (nd .eq. 3) then
        coords(1,:)=[zero,one,one,zero,zero,one,one,zero]
        coords(2,:)=[zero,zero,one,one,zero,zero,one,one]
        coords(3,:)=[zero,zero,zero,zero,one,one,one,one]
      else if (nn .eq. 3) then
        coords(1,:)=[zero,one,zero]
        coords(2,:)=[zero,zero,one]
      else
        coords(1,:)=[zero,one,one,zero]
        coords(2,:)=[zero,zero,one,one]
      end if
      coords=elemLen*coords
!     An annular patch avoids axis singularities during individual
!     nodal perturbations. x below is local, r=coords(1,i) is physical.
      if (types(ie) .eq. 3 .or. types(ie) .eq. 4)
     &  coords(1,:)=coords(1,:)+elemLen
      u=zero
      uold=zero
      do i=1,nn
        idx=(i-1)*nper
        uold(idx+nd+1)=mu0
        uold(idx+nd+2:idx+nd+3)=omega0
        u(idx+nd+1)=mu0
        u(idx+nd+2:idx+nd+3)=omega0
        x=(coords(1,i)-minval(coords(1,:)))/elemLen
        y=coords(2,i)/elemLen
        z=zero
        if (nd .eq. 3) z=coords(3,i)/elemLen
        ux=zero
        uy=zero
        uz=zero
        select case(ib)
        case(2)
          ux=0.04_wp*coords(1,i)
          uy=0.04_wp*coords(2,i)
          if (nd .eq. 3) uz=0.04_wp*coords(3,i)
        case(3)
          lam=1.04_wp
          ux=(lam-one)*coords(1,i)
          if (types(ie) .eq. 3 .or. types(ie) .eq. 4) then
            uy=(one/lam**2-one)*coords(2,i)
     &          +0.03_wp*elemLen*x
          else
            uy=(one/lam-one)*coords(2,i)
            ux=ux+0.03_wp*coords(2,i)
            if (nd .eq. 3) uz=0.02_wp*coords(2,i)
          end if
        case(4,5)
          ux=0.02_wp*coords(1,i)+0.015_wp*elemLen*x*y
          uy=0.01_wp*coords(2,i)-0.01_wp*elemLen*x*y
          if (nd .eq. 3) uz=elemLen*(0.015_wp*z+
     &                                             0.008_wp*y*z)
          u(idx+nd+1)=mu0+0.01_wp*RT*
     &                           (x-0.5_wp+0.3_wp*y+0.2_wp*z)
          if (ib .eq. 5) then
            u(idx+nd+2)=omega0(1)+0.015_wp*RT*
     &                             (x+0.4_wp*y-0.3_wp*z-0.5_wp)
            u(idx+nd+3)=omega0(2)-0.012_wp*RT*
     &                             (0.3_wp*x-y+0.6_wp*z+0.2_wp)
          end if
        end select
        u(idx+1)=ux
        u(idx+2)=uy
        if (nd .eq. 3) u(idx+3)=uz
      end do
      do it=1,ni
        svold((it-1)*4+1:it*4)=
     &                         [props(4),props(16),props(21),zero]
      end do
!     UEL otherwise allocates this only on its first call, which is
!     unsafe when successive cases have different integration sizes.
      if (allocated(globalPostVars)) deallocate(globalPostVars)
      allocate(globalPostVars(1,ni,npv))
      globalPostVars=zero

      call evaluate(u,uold,coords,props,svold,types(ie),
     &              fbars(ie),ni,npv,rhs,ka,ok)
      if (.not. ok) then
        status='invalid_UEL_output'
        return
      end if
      do j=1,ndof
        badcol=j
        h=etaP*max(abs(u(j)),one)
        if (mod(j-1,nper) .lt. nd) h=etaU*max(abs(u(j)),one)
        trial=u
        trial(j)=u(j)+h
        phase='positive_perturbation'
        call evaluate(trial,uold,coords,props,svold,types(ie),
     &                fbars(ie),ni,npv,rp,work,ok)
        if (.not. ok) then
          status='invalid_UEL_output'
          return
        end if
        trial=u
        trial(j)=u(j)-h
        phase='negative_perturbation'
        call evaluate(trial,uold,coords,props,svold,types(ie),
     &                fbars(ie),ni,npv,rm,work,ok)
        if (.not. ok) then
          status='invalid_UEL_output'
          return
        end if
!       Abaqus RHS is minus the residual differentiated by AMATRX.
        kfd(:,j)=-(rp(:,1)-rm(:,1))/(2*h)
      end do
      phase='completed'
      badcol=0
      if (.not. all(ieee_is_finite(kfd))) then
        status='nonfinite_difference'
        return
      end if
      absfro=sqrt(sum((ka-kfd)**2))
      maxabs=maxval(abs(ka-kfd))
      rel=absfro/sqrt(sum(ka**2))
      groups=zero
      maxBlock=zero
      do a=1,4
        call field_indices(a,nd,nn,rowids,nr)
        do b=1,4
          call field_indices(b,nd,nn,colids,nc)
          ba=ka(rowids(1:nr),colids(1:nc))
          bf=kfd(rowids(1:nr),colids(1:nc))
          diff=ba-bf
          na=sqrt(sum(ba**2))
          nf=sqrt(sum(bf**2))
          ne=sqrt(sum(diff**2))
          eb=qnan
          if (na .gt. zero) eb=ne/na
          if (na .eq. zero) nzero=nzero+1
          write(ub,'(*(g0,:,","))') trim(enames(ie)),
     &      trim(bnames(ib)),trim(fields(a)),trim(fields(b)),
     &      na,nf,ne,eb,na .eq. zero
          cat=4
          if (a .eq. 1 .and. b .eq. 1) cat=1
          if (a .eq. 1 .and. b .gt. 1) cat=2
          if (a .gt. 1 .and. b .eq. 1) cat=3
          if (ieee_is_finite(eb)) then
            groups(cat)=max(groups(cat),eb)
            maxBlock=max(maxBlock,eb)
          end if
        end do
      end do
      flush(ub)
      if (dumpEntries) then
        do i=1,ndof
          do j=1,ndof
            write(ud,'(*(g0,:,","))') trim(enames(ie)),
     &        trim(bnames(ib)),i,j,ka(i,j),kfd(i,j),
     &        abs(ka(i,j)-kfd(i,j))
          end do
        end do
      end if
      status='evaluated'

      end subroutine run_case

!     This wrapper is a separate internal procedure: Fortran does not
!     require nested internal procedures. All case data are passed in.

      subroutine evaluate(v,vold,coords,props,svold,jtype,
     &                    fbar,ni,npv,rhs,mat,ok)
      real(wp), intent(in) :: v(:),vold(:),coords(:,:),props(:)
      real(wp), intent(in) :: svold(:)
      integer, intent(in) :: jtype,fbar,ni,npv
      real(wp), intent(out) :: rhs(:,:),mat(:,:)
      logical, intent(out) :: ok
      real(wp) :: sv(size(svold)),du(size(v),1),vel(size(v))
      real(wp) :: acc(size(v)),predef(2,1,size(coords,2))
      real(wp) :: energy(8),time(2),params(3),pnewdt
      real(wp) :: adlmag(1,1),ddlmag(1,1)
      integer :: jprops(5),jdltyp(1,1),flags(5),ndof,nn,nd,it

      interface
        subroutine UEL(rhs,amatrx,svars,energy,ndofel,nrhs,nsvars,
     &   props,nprops,coords,mcrd,nnode,uall,duall,vel,accn,jtype,
     &   time,dtime,kstep,kinc,jelem,params,ndload,jdltyp,adlmag,
     &   predef,npredf,lflags,mlvarx,ddlmag,mdload,pnewdt,
     &   jprops,njprops,period)
        import wp
        integer, intent(in) :: ndofel,nrhs,nsvars,nprops,mcrd
        integer, intent(in) :: nnode,jtype,kstep,kinc,jelem,ndload
        integer, intent(in) :: npredf,mlvarx,mdload,njprops
        integer, intent(in) :: jdltyp(mdload,*),lflags(*),jprops(*)
        real(wp), intent(in) :: props(*),coords(mcrd,nnode)
        real(wp), intent(in) :: uall(ndofel),duall(mlvarx,*)
        real(wp), intent(in) :: vel(ndofel),accn(ndofel),time(2)
        real(wp), intent(in) :: dtime,params(*),adlmag(mdload,*)
        real(wp), intent(in) :: predef(2,npredf,nnode)
        real(wp), intent(in) :: ddlmag(mdload,*),period
        real(wp), intent(out) :: rhs(mlvarx,*),amatrx(ndofel,ndofel)
        real(wp), intent(out), optional :: svars(*),energy(8)
        real(wp), intent(out), optional :: pnewdt
        end subroutine UEL
      end interface

      ndof=size(v)
      nn=size(coords,2)
      nd=size(coords,1)
!     Restore exactly the same previous state for every UEL call.
      sv=svold
      du(:,1)=v-vold
      vel=zero
      acc=zero
      predef=zero
      energy=zero
      params=zero
      adlmag=zero
      ddlmag=zero
      jdltyp=0
      time=zero
      pnewdt=one
      flags=[72,1,1,0,0]
      jprops=[ni,fbar,1,5,npv]
!     NaNs expose incomplete writes rather than producing false zeros.
      rhs=qnan
      mat=qnan
!     KSTEP=1,KINC=1 makes the material initialize the previous state
!     from properties, independently of the incoming SVARS values.
      call UEL(rhs,mat,sv,energy,ndof,1,size(sv),
     & props,size(props),coords,nd,nn,v,du,vel,acc,jtype,time,
     & dt,1,1,1,params,0,jdltyp,adlmag,predef,
     & 1,flags,ndof,ddlmag,1,pnewdt,jprops,5,dt)
      ok=ieee_is_finite(pnewdt)
      if (pnewdt .lt. one) ok=.false.
      ok=ok .and. all(ieee_is_finite(rhs))
      ok=ok .and. all(ieee_is_finite(mat))
      ok=ok .and. all(ieee_is_finite(sv))
      do it=1,ni
        if (sv(4*(it-1)+1) .le. zero .or.
     &      sv(4*(it-1)+1) .ge. one) ok=.false.
        if (any(sv(4*(it-1)+2:4*(it-1)+3) .le. zero))
     &    ok=.false.
      end do
      end subroutine evaluate

      subroutine field_indices(field,nd,nn,ids,n)
      integer, intent(in) :: field,nd,nn
      integer, intent(out) :: ids(:),n
      integer :: node,d,offset
      n=0
      do node=1,nn
        offset=(node-1)*(nd+3)
        if (field .eq. 1) then
          do d=1,nd
            n=n+1
            ids(n)=offset+d
          end do
        else
          n=n+1
          ids(n)=offset+nd+field-1
        end if
      end do
      end subroutine field_indices

      end program pegel_tangent_suite

!     Abaqus utility stubs for standalone execution.
      subroutine XIT
      write(*,'(A)') 'UEL called XIT; see pegel_suite.log.'
      stop 2
      end subroutine XIT

      subroutine GETJOBNAME(jobName,lenJobName)
      implicit none
      integer, intent(out) :: lenJobName
      character(len=256), intent(out) :: jobName
      jobName='pegel_suite'
      lenJobName=len_trim(jobName)
      end subroutine GETJOBNAME

      subroutine GETOUTDIR(outDir,lenOutDir)
      implicit none
      integer, intent(out) :: lenOutDir
      character(len=256), intent(out) :: outDir
      outDir='.'
      lenOutDir=1
      end subroutine GETOUTDIR
