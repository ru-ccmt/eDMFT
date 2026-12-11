! @Copyright 2007 Kristjan Haule
! 

PROGRAM DMFT2
  USE param, only: nsym, filename_V_nsh, filename_V_sph, filename_V_vns, lxdos, nemax0, nemin0, nkpt, nmat, nume, numkpt, nwave
  USE param, only: lmax2
  USE defs, only: Ry2eV
  USE reallocate, only: 
  USE ams, only: init_ams
  USE structure, only : natm, mult, rotij, tauij, pos, rotloc, BR1, read_precise_positions, ReadStructure,  WriteInfoStructure, DeallocateStructure, rot_spin_quantization, lattic
  USE xa2, only: init_xa2
  USE com, only: ef, elecn, emax, emin, nat, rel
  USE char, only: efmod, modus, modus1
  USE dmfts, only: Qcomplex, iso, natom, crotloc, DM_EF, DM_Emin, DM_Emax, shft, iatom, Read_indmfl, DeallocateDmf
  USE dmfts, only: ll, nl
  USE sym2,  only: init_sym2, iord, iz, tau
  USE dmft_stress, only: Qstress
  USE stress_kb, only: STRESS
  USE com_mpi
  IMPLICIT NONE
  REAL*8        :: GMAX
  CHARACTER*4   :: RCFILE
  CHARACTER*5   :: COORD, CHARS, DUMMY
  CHARACTER*11  :: STATUS,FORM                                      
  CHARACTER*67  :: ERRMSG
  CHARACTER*80  :: DEFFN, ERRFN
  CHARACTER*180 :: FNAME,FNAME1,fnamehelp
  character(180) :: in1_path, legacy_in1, struct_path, indmf2_path
  integer :: ef_unit, in1_unit, requested_lmax, lnsmax, probe_size
  real*8 :: rkmax
  CHARACTER*200 :: vec_up, vec_dn, ene_up, ene_dn
  LOGICAL       :: helpfiles!, Qident
  integer       :: use_shared_map, expected_points, raw_unit, raw_job, raw_count
  integer :: mapped_total, row_total
  character(16) :: count_tag
  logical       :: map_exists, has_ef_file
  character(1024) :: raw_line
  character(180) :: raw_host
  character(1) :: sep1,sep2
  INTEGER       :: i, loro, latom
  REAL*8        :: sw(3), sumw, BR1inv(3,3)
  INTEGER       :: INDEX, INDEX1, MI, JR, JC, fh_dos, lngth, ios, ivector, inkp, ik_start
  REAL*8        :: POST(3), BKRLOC(3,3)
  REAL*8        :: TTOTAL_w, TFOUR_w, PFOUR_w, TCLM_w, PCLM_w, TFERMI_w, PFERMI_w
  REAL*8        :: cost, cosf, eseper, fi, sint, sinf, theta
  REAL*8        :: Tstart_w, ttime, tstart, tfour, tclm, tfermi, ttotal, PFERMI, PCLM, PFOUR
  INTEGER       :: nspin1, icase, INFO, IRECL, IUNIT, jatom, kxmax, kymax, kzmax
  INTEGER       :: identity3(3,3), diff, ig, j1, j2
  save ttotal,tfermi,tclm,tfour,tstart,errfn
  
  CALL start_MPI()

  fh_dos = 500
  Qcomplex=.FALSE.
  nspin1=2
  RCFILE='NOFI'
  fnamehelp=''
  helpfiles=.false.
  iso=1
  !-----------------------------------------------------------------------  
  !                                                                       
  indmf2_path = ''
  in1_path = ''
  legacy_in1 = ''
  struct_path = ''
  CALL init_ams

  CALL GTFNAM(DEFFN,ERRFN)

  if (myrank.EQ.master) CALL ERRFLG(ERRFN,'Error in DMFT2')

  OPEN (1,FILE=DEFFN,STATUS='OLD',ERR=910)
  
  DO
     READ (1,*,END=20,ERR=960) IUNIT,FNAME,STATUS,FORM,IRECL
     lngth = Len_Trim(FNAME)
     if (iunit==2) then
        indmf2_path = FNAME
        cycle
     endif
     if (iunit==5) then
        if (myrank==master) then
           open(iunit,file=FNAME,status='old',action='read',iostat=ios)
           if (ios/=0) call abort_dmft2('Cannot open '//trim(FNAME))
        endif
        cycle
     endif
     if (iunit==9901) then
        ! Unit 3 can name the same complex IN1. Open only the selected path.
        in1_path = FNAME
        cycle
     endif
     if (iunit==20) struct_path = FNAME
     if ( FNAME(lngth-1:lngth).EQ.'_x' ) then
        FNAME = FNAME(:lngth-2)
        if(iunit.eq.9 .or. iunit.eq.10) vector_para = .True.
     else if (iunit.EQ.6) then
        if (myrank.eq.master) then
           print *, 'Opening', FNAME
           OPEN(IUNIT,FILE=FNAME,STATUS=STATUS,FORM=FORM,ERR=920)
        else if (fastFilesystem) then
           CALL FilenameMPI(FNAME)    ! Each processor will have different information file
           OPEN(IUNIT,FILE=FNAME,STATUS=STATUS,FORM=FORM,ERR=920)
        endif
        cycle
     else if (iunit.eq.8 .or. iunit.eq.21 .or. iunit.eq.fh_dos .or. iunit.eq.15) then 
        if (myrank.eq.master) OPEN(IUNIT,FILE=FNAME,STATUS=STATUS,FORM=FORM,ERR=920)
     else if (iunit.eq.29 .or. iunit.eq.30 .or. iunit .eq. 31 .or. iunit.eq.18 .or. iunit.eq.9902 .or. iunit.eq.9919) then
        ! Energy file and potential file! Do not do anything yet
        if (iunit.eq.18) filename_V_sph = FNAME
        if (iunit.eq.9902) filename_V_nsh = FNAME
        if (iunit.eq.9919) filename_V_vns = FNAME
     else
        OPEN(IUNIT,FILE=FNAME,STATUS=STATUS,FORM=FORM,ERR=920)
     endif
     
     if(iunit.eq.9)  VECFN(1)=FNAME
     if(iunit.eq.10) VECFN(2)=FNAME
     if(iunit.eq.30) VECFN(3)=FNAME
     if(iunit.eq.31) VECFN(4)=FNAME
     
     if(iunit.eq.18) then
        do i=180,5,-1
           if(fname(i:i).ne.' ') then
              if(fname(i-2:i).eq.'vsp') nspin1=1
              CYCLE
           endif
        enddo
     endif
     if(iunit.eq.12) then
        do i=180,6,-1
           if(fname(i:i).ne.' ') then
              if(fname(i-5:i).eq.'normso') then
                 Qcomplex=.TRUE.
                 iso=2
              endif
           endif
        enddo
     endif
     if(iunit.eq.13) fname1=fname
     close(13)
     if(iunit.eq.3) then
        read(iunit,'(A5)',iostat=ios) CHARS
        if (ios>0) call abort_dmft2('Cannot read complex IN1 probe '//trim(fname))
        if (ios==0) then
           Qcomplex=.true.
           legacy_in1=fname
        else if (lngth>=5) then
           if (fname(lngth-4:lngth)=='.in1c') legacy_in1=fname(:lngth-1)
        endif
        close(iunit)
     end if
  ENDDO
20 CONTINUE
  CLOSE (1)
  ! An explicit producer input takes precedence over a stale complex probe.
  ! Spin-orbit vectors are complex for either choice of scalar LAPW1 input.
  lngth=len_trim(in1_path)
  if (lngth>=4 .and. iso/=2) then
     if (in1_path(lngth-3:lngth)=='.in1') Qcomplex=.false.
     if (lngth>=5) then
        if (in1_path(lngth-4:lngth)=='.in1c') Qcomplex=.true.
     endif
  endif
  ! Older definitions only identify the complex IN1 probe and structure.
  if (len_trim(in1_path)==0) in1_path=legacy_in1
  if (len_trim(in1_path)==0) then
     lngth=len_trim(struct_path)
     if (lngth>=7) then
        if (struct_path(lngth-6:lngth)=='.struct') then
           in1_path=struct_path(:lngth-7)//'.in1'
           inquire(file=trim(in1_path)//'c',size=probe_size)
           if (probe_size>0) then
              in1_path=trim(in1_path)//'c'
              Qcomplex=.true.
           endif
        endif
     endif
  endif
  if (myrank==master) then
     open(newunit=in1_unit,file=in1_path,status='old',action='read',iostat=ios)
     if (ios/=0) call abort_dmft2('Cannot open LAPW1 input '//trim(in1_path))
     read(in1_unit,'(a)',iostat=ios) raw_line
     if (ios==0) read(in1_unit,'(a)',iostat=ios) raw_line
     if (ios==0) read(raw_line,*,iostat=ios) rkmax,requested_lmax,lnsmax
     close(in1_unit)
     if (ios/=0) call abort_dmft2('Invalid angular cutoff record in '//trim(in1_path))
  endif
  call Bcast_Size(requested_lmax)
  
  if (nprocs.EQ.1) then
     write(6,*)'Running DMFT in single processor mode'
     !write(6,*)' '
  else if (Qprint) then
     write(6,*)'Running DMFT in mpi mode'
     !write(6,*)' '
  endif
  
  call ReadStructure(20,nat,rel,lxdos)
  ! natm = sum(mult)  ! ndif==natm
  !                                                                       
  !.....READ IN SYMMETRY OPERATIONS AND NONPRIMITIVE TRANSLATIONS         
  READ(20,'(i4)') IORD                                                  
  CALL init_sym2(iord)
  DO  ig=1,iord
     READ(20,111) ( (iz(J1,J2,ig),J1=1,3),TAU(J2,ig), J2=1,3 )
  enddo
  call read_precise_positions(20, pos)
111 FORMAT(3(3I2,F11.8/))                                              
  !
  ! The symmetry operations iz have just been read. Now correct it if necessary:
  identity3(:,:)=0
  identity3(1,1)=1
  identity3(2,2)=1
  identity3(3,3)=1
  do ig=1,iord
     diff = sum(abs(iz(:,:,ig)-identity3(:,:)))
     if (diff.eq.0) exit
  enddo
  !print *, 'Found identity at ig=', ig
  if (ig.ne.1) then
     if (ig.eq.iord+1) then
        WRITE(6,*) 'ERROR : Could not find indenity among symmetry operations'
     endif
     CALL swapGroup(iz(:,:,ig),tau(:,ig),iz(:,:,1),tau(:,1))
  endif
  
  if (Qprint) CALL WriteInfoStructure(6, nat)
  
  ALLOCATE (rotij(3,3,natm),tauij(3,natm))
  nsym=iord
  !.....DEFINE ROTATION MATRICES IN NONSYMMORPHIC CASE                    
  CALL ROTDEF(iz,tau,iord,nat,pos,natm,rotij,tauij,mult,lattic)
  
  !.....READING case.in2 file
  if (myrank==master) then
     read(5,1003,iostat=ios) MODUS, MODUS1, coord
     if (ios/=0) call abort_dmft2('Cannot read case.in2 mode.')
     ! Only EMIN and ELECN are used from the second record.
     read(5,*,iostat=ios) EMIN, ELECN
     if (ios/=0) call abort_dmft2('Cannot read case.in2 electron count.')
     read(5,1004,iostat=ios) efmod,ef
     if (ios/=0) call abort_dmft2('Cannot read case.in2 integration method.')
     do i=1,nat
        read(5,'(a)',iostat=ios) DUMMY
        if (ios/=0) call abort_dmft2('Missing case.in2 harmonic record.')
     enddo
     read(5,*,iostat=ios) GMAX
     if (ios/=0) call abort_dmft2('Cannot read case.in2 GMAX.')
     read(5,'(a4)',iostat=ios) RCFILE
     if (ios<0) RCFILE='NOFI'
     if (ios>0) call abort_dmft2('Cannot read case.in2 reciprocal-list flag.')
     rewind 5
     read(5,1234) DUMMY  ! Position unit 5 at the first harmonic record for l2main.
  endif
  call Bcast_text(MODUS)
  call Bcast_text(MODUS1)
  call Bcast_text(coord)
  call Bcast_text(efmod)
  call Bcast_text(RCFILE)
  call Bcast_MPI(EMIN)
  call Bcast_MPI(ELECN)
  call Bcast_MPI(ef)
  call Bcast_MPI(GMAX)
  Qstress = (trim(MODUS).eq.'STR' .or. trim(MODUS).eq.'STRF')
  STRESS = Qstress
  if (Qprint) write(6,*) ' Modus: ', MODUS
  if (Qprint) write(6,*) ' Analytic stress: ', Qstress
  EMAX=ef+100.
  if (myrank.EQ.master) write(21,720)gmax
  
  if (Qprint) WRITE(6,*) 'RECPR LIST: ',RCFILE
  if (Qprint) WRITE(6,870)  COORD
  
  CALL LATGEN(nat)
  
  CALL CPUTIM(ttime)
  tstart = ttime
  call walltim(ttime)
  tstart_w = ttime

!!!! This generates reciprocal vectors for dmft2 calculations
!!!! These are in general different than what is needed in lapw1 for the hamiltonian.
  CALL RECFIL(FNAME1,GMAX,RCFILE,KXMAX,KYMAX,KZMAX,NWAVE)
  
  nvector=0
  vectors=0
  expected_points=-1
  mapped_total=-1
  if (vector_para) then
     ! The DEF requests split vectors. The common dftKS map is read on
     ! rank zero. Converted WIEN2k layouts may assign several shards, or
     ! none, to a rank. All ranks must take the same collective branch.
     use_shared_map=0
     if (myrank==master) then
        inquire(file='_processes_',exist=map_exists)
        if (map_exists) use_shared_map=1
     endif
     call Bcast_Size(use_shared_map)
     if (use_shared_map==1) then
        if (myrank==master) then
           open(999,file='_processes_',status='old',action='read',iostat=ios)
           if (ios/=0) call abort_dmft2('Cannot read native split-vector map _processes_.')
        endif
        call Scatter_Vector_data()
        if (myrank==master) close(999)
     else
        FNAME='_processes_'
        call FilenameMPI2(FNAME)
        inquire(file=FNAME,exist=map_exists)
        if (map_exists) then
           open(999,file=FNAME,status='old',action='read',iostat=ios)
           if (ios/=0) call abort_dmft2('Cannot read '//trim(FNAME))
           do
              read(999,'(a)',iostat=ios) raw_line
              if (ios<0) exit
              if (ios/=0) call abort_dmft2('Unreadable row in '//trim(FNAME))
              if (len_trim(raw_line)==0) cycle
              read(raw_line,*,iostat=ios) ivector,inkp,ik_start,vec_up,vec_dn,ene_up,ene_dn
              if (ios/=0) call abort_dmft2('Incomplete row in '//trim(FNAME))
              if (inkp<0.or.ik_start<0) call abort_dmft2('Invalid row in '//trim(FNAME))
              ! New WIEN2k maps carry a backward-compatible mesh count;
              ! legacy seven-field rows still work.
              count_tag=''
              read(raw_line,*,iostat=ios) ivector,inkp,ik_start,vec_up,vec_dn,ene_up,ene_dn,count_tag
              if (ios==0.and.count_tag=='nk_total') then
                 read(raw_line,*,iostat=ios) ivector,inkp,ik_start,vec_up,vec_dn,ene_up,ene_dn,count_tag,row_total
                 if (ios/=0) call abort_dmft2('Invalid mesh count in '//trim(FNAME))
                 if (row_total<=0.or.(mapped_total>=0.and.mapped_total/=row_total)) &
                      call abort_dmft2('Inconsistent mesh count in '//trim(FNAME))
                 mapped_total=row_total
              endif
              if (nvector==size(vectors,1)) call abort_dmft2('Too many vector shards on one rank in '//trim(FNAME))
              nvector=nvector+1
              vectors(nvector,:)=[ivector,inkp,ik_start]
              fvectors(nvector,:)=[vec_up,vec_dn,ene_up,ene_dn]
           enddo
           close(999)
        endif
        ! When WIEN2k's original job list is present, it also detects an
        ! omitted final shard: the remaining intervals alone look complete.
        if (myrank==master) then
           inquire(file='.processes',exist=map_exists)
           if (map_exists) then
              open(newunit=raw_unit,file='.processes',status='old',action='read',iostat=ios)
              if (ios/=0) call abort_dmft2('Cannot read WIEN2k .processes')
              do
                 read(raw_unit,'(a)',iostat=ios) raw_line
                 if (ios<0) exit
                 if (ios/=0) call abort_dmft2('Cannot read WIEN2k .processes')
                 read(raw_line,*,iostat=ios) raw_job
                 if (ios/=0) cycle  ! init:, residue:, and blank lines
                 read(raw_line,*,iostat=ios) raw_job,sep1,raw_host,sep2,raw_count
                 if (ios/=0) call abort_dmft2('Incomplete WIEN2k job row in .processes')
                 if (sep1/=':'.or.sep2/=':') &
                      call abort_dmft2('Invalid WIEN2k job row in .processes')
                 if (raw_count<0) call abort_dmft2('Negative k-point count in .processes')
                 expected_points=max(0,expected_points)+raw_count
              enddo
              close(raw_unit)
           endif
        endif
        call Bcast_Size(expected_points)
     endif
     if (Qprint) write(6,*) 'Vector files are read in parallel mode'
  else
     nvector=1
  endif

  call resolve_vector_cutoff(requested_lmax,in1_path,nat,iso,lmax2)

!!!! Begining of DMFT specific reading !!!!!
  ! Reading case.indmf2
  call load_indmf2(indmf2_path)
  ! Reading case.indmfl
  call Read_indmfl(7, 6, nemin0, nemax0, loro, rotloc, mult, nat, natm, &
       (trim(modus).eq.'FOR' .or. trim(modus).eq.'STRF'), Qprint )

  do i=1,natom
     if (any(ll(i,:nl(i))>lmax2)) call abort_dmft2('Projector channel exceeds the IN1 wave cutoff.')
  enddo

  ! For spin-orbit coupling crates transformation "rot_spin_quantization", which rotates from spin quantization axis to global cartesian coordinate system
  !....reading *.inso
  if (iso.eq.2) then
     do i=1,3
        read(4,*)
     end do
     read(4,*)sw(1),sw(2),sw(3)
     if (Qprint) WRITE(6,*) 'so-dir=', sw(:)
     call angle(sw,theta,fi)
     if (Qprint) write(6,126) theta,fi
     !.... test of collinearity of the z-axis with spin quantization axis
     cost=dcos(theta)
     cosf=dcos(fi)
     sint=dsin(theta)
     sinf=dsin(fi)
     rot_spin_quantization(1,1)=cosf*cost
     rot_spin_quantization(1,2)=-sinf
     rot_spin_quantization(1,3)=cosf*sint
     rot_spin_quantization(2,1)=sinf*cost
     rot_spin_quantization(2,2)=cosf
     rot_spin_quantization(2,3)=sinf*sint
     rot_spin_quantization(3,1)=-sint
     rot_spin_quantization(3,2)=0
     rot_spin_quantization(3,3)=cost
  else
     rot_spin_quantization(:,:)=0.d0
     rot_spin_quantization(1,1)=1.d0
     rot_spin_quantization(2,2)=1.d0
     rot_spin_quantization(3,3)=1.d0
  end if  ! spin-orbit
  
  ! EF.dat overrides the indmf2 chemical potential when present.
  if (myrank==master) then
     inquire(file='EF.dat',exist=has_ef_file)
     if (has_ef_file) then
        open(newunit=ef_unit,file='EF.dat',status='old',action='read',iostat=ios)
        if (ios/=0) call abort_dmft2('Cannot open EF.dat.')
        read(ef_unit,*,iostat=ios) DM_EF
        close(ef_unit)
        if (ios/=0) call abort_dmft2('Cannot read chemical potential from EF.dat.')
        write(6,*) 'Found EF.dat and EF is ', DM_EF
        DM_EF = DM_EF/Ry2eV
     endif
  endif
  call Bcast_MPI(DM_EF)

  CALL INIT_ENERGY_FILE(sumw, nkpt, numkpt, nmat, nume)  ! This computes weights and also reads all k-points
  
  if (mapped_total>=0.and.numkpt/=mapped_total) &
       call abort_dmft2('Incomplete WIEN2k split-vector layout: actual k-point count differs from the complete process map.')
  if (expected_points>=0.and.numkpt/=expected_points) &
       call mesh_failure('The split-vector k-point count disagrees with WIEN2k .processes. Regenerate the matching maps.')
  if (vector_para) call check_vector_coverage(numkpt)

  if (Qprint) write(6, 877) DM_Emin,DM_Emax  ! Energy window
  if (Qprint) write(6, 887) natom      ! Projected density of states calculation for xxx atoms

  if (.not. vector_para) then
     vectors(1,2)=numkpt
  endif

  
  CALL init_xa2(nume,nkpt)  !  allocates WEIGHT, E, NE

  eseper = DM_EMIN
  
  if (Qprint) WRITE(6,*) 'sumw=', sumw, 'eseper=', eseper
  
  if (Qprint)  WRITE(6,1060)  ELECN,EF
  
  if (myrank.EQ.master) WRITE(21,1060) ELECN,0.0
  
  if (myrank.EQ.master) then
     !call INVERSSYMDEF(BR1,BR1inv)
     call inv_3x3(BR1,BR1inv)
     INDEX = 0
     DO JATOM=1, NAT
        INDEX1 = INDEX+1
        DO MI=1, MULT(JATOM)
           INDEX = INDEX + 1

           POST = matmul(POS(:,index1), ROTIJ(:,:,index))
           POST = POST + TAUIJ(:,index) + shft(INDEX,:)
           
           write(6,'(A,I2,A)',advance='no') 'Actual position of atom ', INDEX, ' is:'
           write(6,'(f10.6,2x,f10.6,2x,f10.6)') POST
           write(6,'(A)') 'The local coordinate system (withoth user rotation "locrot") is:'
           do i=1,3
              write(6,'(3F8.2,3x,F7.3)') ROTIJ(i,:,index), TAUIJ(i,index)
           enddo
        ENDDO
     ENDDO
     
     write(6,*)
     write(6,'(A)',advance='no') 'The local coordinate systems on correlated atoms '
     write(6,'(A)') 'including users rotation ("locrot") are'
     DO icase=1,natom
        latom = iatom(icase)
        write(6, '(A,I3,1x,A,1x,I3,1x,A)') 'catom', icase, '( atom', latom, ')'
        BKRLOC = matmul(crotloc(:,:,icase),matmul(BR1, matmul(rotij(:,:,latom),BR1inv) ))
        DO JR=1,3
           WRITE(6, '(3F10.5)') (BKRLOC(JR,JC),JC=1,3) 
        ENDDO
        WRITE(6,*)
     ENDDO
     write(6,*)
  endif
  
  CALL CPUTIM(TTIME)
  TFERMI=TTIME                                        
  call walltim(TTIME)
  TFermi_w=TTIME

  !.....CALCULATE CHARGE DENSITY CLM(R) IN SPHERES,  PARTIAL CHARGES      
  call l2main(coord,NSPIN1,sumw,TCLM,TCLM_w,TFOUR,TFOUR_w) !!!! SHOULD BE CHANGED

  call DeallocateStructure()
  call DeallocateDmf()
  
  !.....CALCULATE CPUTIME REQUIRED                                        
  TTOTAL=TFOUR-TSTART                                               
  TFOUR=TFOUR-TCLM                                                  
  PFOUR=TFOUR/TTOTAL*100.                                           
  TCLM=TCLM-TFERMI                                                  
  PCLM=TCLM/TTOTAL*100.                                             
  TFERMI=TFERMI-TSTART                                              
  PFERMI=TFERMI/TTOTAL*100.                                         
  if (Qprint) then
     WRITE(6,2000)                                                     
     WRITE(6,2010) TTOTAL,100.0
     WRITE(6,2020) TFERMI,PFERMI
     WRITE(6,2030) TCLM,PCLM
     WRITE(6,2040) TFOUR,PFOUR
  endif
  TTOTAL_w=TFOUR_w-TSTART_w                                               
  TFOUR_w=TFOUR_w-TCLM_w                                                  
  PFOUR_w=TFOUR_w/TTOTAL_w*100.                                           
  TCLM_w=TCLM_w-TFERMI_w                                                  
  PCLM_w=TCLM_w/TTOTAL_w*100.                                             
  TFERMI_w=TFERMI_w-TSTART_w                                              
  PFERMI_w=TFERMI_w/TTOTAL_w*100.                                         
  if (Qprint) then
     WRITE(6,2001)                                                     
     WRITE(6,2010) TTOTAL_w,100.0
     WRITE(6,2020) TFERMI_w,PFERMI_w
     WRITE(6,2030) TCLM_w,PCLM_w
     WRITE(6,2040) TFOUR_w,PFOUR_w
  endif
  if (myrank.EQ.master) CALL ERRCLR(ERRFN)

  CALL stop_MPI()

  if (myrank.eq.master) then
     STOP ' DMFT2 END'
  else
     STOP
  endif
  !
  !        error handling
  !
910 INFO = 1
  !
  !        'lapw2.def' couldn't be opened
  !
  WRITE (ERRMSG,9000) FNAME
  CALL OUTERR('DMFT2',ERRMSG)
  GOTO 999
920 INFO = 2
  !
  !        file FNAME couldn't be opened
  !
  WRITE (ERRMSG,9010) IUNIT
  CALL OUTERR('DMFT2',ERRMSG)
  WRITE (ERRMSG,9020) FNAME
  CALL OUTERR('DMFT2',ERRMSG)
  WRITE (ERRMSG,9030) STATUS, FORM
  CALL OUTERR('DMFT2',ERRMSG)
  GOTO 999
960 INFO = 7
  !
  !        Error reading file 'lapw2.def'
  !
  WRITE (ERRMSG,9040) FNAME
  CALL OUTERR('DMFT2',ERRMSG)
  GOTO 999

970 INFO = 8
  !
  ! Error in parallel: could not find .processes.x
  !
  WRITE (ERRMSG,'(A,A)')  'file open error:', trim(ADJUSTL(FNAME))
  CALL OUTERR('DMFT',ERRMSG)
  GOTO 999
999 STOP 'DMFT2 - Error. Check file dmft2.error'
  !                                                                       
720 FORMAT(':GMA  :',' POTENTIAL AND CHARGE CUT-OFF',f7.2,' Ry**.5')
870 FORMAT(3X,'TYPE OF COORDINATES IN DSPLIT= ',A5)                   
1003 FORMAT(A5,a5,a5)                                                        
1004 FORMAT(A5,f10.5)                                                        
1060 FORMAT(//,':NLDA  :',1X,'NUMBER OF ELECTRONS',10X,'=',F8.3,//   ,':FLDA  :',1X,'F E R M I - ENERGY',11X,'= ',F9.5)            
1234 FORMAT(//,1A)
2000 FORMAT(//,3X,'=====>>> CPU TIME SUMMARY',/)                       
2001 FORMAT(//,3X,'=====>>> WALL TIME SUMMARY',/)                       
2010 FORMAT(12X,'TOTAL       : ',F8.1,5X,'... ',F4.0,' PERCENT')       
2020 FORMAT(12X,'PART FERMI  : ',F8.1,5X,'... ',F4.0,' PERCENT')       
2030 FORMAT(12X,'PART CLM    : ',F8.1,5X,'... ',F4.0,' PERCENT')       
2040 FORMAT(12X,'PART FOURIR : ',F8.1,5X,'... ',F4.0,' PERCENT')       
9000 FORMAT('can''t open definition file ',A40)
9010 FORMAT('can''t open unit: ',I2)
9020 FORMAT('       filename: ',A50)
9030 FORMAT('         status: ',A,'  form: ',A)
9040 FORMAT('Error reading file: ',A47)
877 FORMAT(' Energy/band window:',f10.4,' < E < ',f10.3)
887 FORMAT(' Greens function calculation for',i3,' atoms')
126 FORMAT(' Magnetic system with s-o coupling; M theta, phi:',2f8.4)
END PROGRAM DMFT2


subroutine swapGroup(iz1,tau1,iz2,tau2)
  IMPLICIT NONE
  INTEGER, intent(inout) :: iz1(3,3), iz2(3,3)
  REAL*8,  intent(inout) :: tau1(3), tau2(3)
  ! locals
  INTEGER :: izx(3,3)
  REAL*8  :: taux(3)
  izx(:,:) = iz1(:,:)
  iz1(:,:) = iz2(:,:)
  iz2(:,:) = izx(:,:)
  taux(:) = tau1(:)
  tau1(:) = tau2(:)
  tau2(:) = taux(:)
end subroutine swapGroup
