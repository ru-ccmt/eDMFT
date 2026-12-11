! Run in a temporary directory, e.g. mpirun -n 4 ./test_indmf2_mpi
program test_indmf2_mpi
  use com_mpi, only: start_MPI, stop_MPI, myrank, master, load_indmf2, abort_dmft2
  use dmfts, only: mode, recomputeEF, DM_EF, mixEF, Q_ETOT, Temperature, WL
  implicit none
  real(8), parameter :: ry=13.60569253d0
  character, parameter :: modes(3)=['c','e','m']
  character(60) :: path
  integer :: i,u
  real(8) :: expected_wl
  call start_MPI()
  do i=1,size(modes)
     path='absent-on-workers.indmf2'
     if (myrank==master) then
        path='test.indmf2'
        open(newunit=u,file=path,status='replace')
        write(u,'(a)') '# mode EF recomputeEF mixEF Q_ETOT Temperature'
        write(u,*) modes(i), 7.d0+i, i-1, 0.25d0*i, i==2, 0.01d0*i
        if (i==3) write(u,*) 2.75d0
        close(u)
     endif
     call load_indmf2(path)
     expected_wl=merge(2.75d0,1.d0,i==3)/ry
     if (mode/=modes(i) .or. recomputeEF/=i-1 .or. (Q_ETOT.neqv.(i==2)) .or. &
         abs(DM_EF-(7.d0+i)/ry)>1.d-13 .or. abs(mixEF-0.25d0*i)>1.d-13 .or. &
         abs(Temperature-0.01d0*i)>1.d-13 .or. abs(WL-expected_wl)>1.d-13) &
          call abort_dmft2('indmf2 broadcast returned inconsistent controls')
  enddo
  if (myrank==master) print *, 'indmf2 controls passed'
  call stop_MPI()
end program test_indmf2_mpi
