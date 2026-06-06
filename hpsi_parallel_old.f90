module hpsi
      use global
      use fft_mod
      use t_matrx 
      use mpi
      use omp_lib
      implicit none
      
      ! Kinetic energy arrays (local portions)
      real*8, allocatable :: q1kin(:), q2kin(:), q1c(:), q2c(:)
      real*8, allocatable :: dvrq1(:,:,:), dvrq2(:,:,:)
      real*8             :: u(omega:ng-1,ng)
      real*8, allocatable :: q1k(:), q2k(:)
      
      ! Split-operator evolution arrays
      complex*16, allocatable :: q1so(:), q2so(:)
      complex*16, allocatable :: dvrq1so(:,:,:), dvrq2so(:,:,:)
      
      ! Communication buffers for parallel FFT operations
      complex*16, allocatable :: fft_send_buf_x(:), fft_recv_buf_x(:)
      complex*16, allocatable :: fft_send_buf_y(:), fft_recv_buf_y(:)
      
      ! MPI derived datatypes for efficient communication
      integer :: slice_type_x, slice_type_y
      
      contains

!------------------------------------------------------------
      subroutine hsi(psi,hpsi,w1,w2,w3,w4)

      complex*16, intent(in)  :: psi(:,:,:)  ! Local portion (ng_local, ny_local, nx_local)
      complex*16, intent(out) :: hpsi(:,:,:)  ! Local portion 
      complex*16, intent(out), optional :: w1(:,:,:),w2(:,:,:),w3(:,:,:),w4(:,:,:) 
      integer :: icount = 0
      integer :: i,j,k1,k2

      ! Initialize kinetic energy operators on first call
      if(icount == 0) then
        call ke_parallel()
        call setup_mpi_types()
        icount = icount + 1
      endif

      ! Initialize output arrays
      hpsi = (0.d0,0.d0)
      
      ! Kinetic energy along R (requires parallel FFT)
      if (present(w1)) then
        w1 = psi
        call tcapr_parallel(w1, q1kin)
      else
        ! If w1 not requested, compute directly into temporary
        call tcapr_parallel(psi, q1kin, hpsi)
      endif
 
      ! Kinetic energy along r (requires parallel FFT)
      if (present(w2)) then
        w2 = psi
        call tsmlr_parallel(w2, q2kin)
        if (.not. present(w1)) then
          hpsi = hpsi + w2
        endif
      else
        ! Compute directly and add to hpsi
        call tsmlr_parallel(psi, q2kin, hpsi)
      endif

      ! Angular kinetic energy (DVR - local operation)
      if (present(w3)) then
        call compute_angular_ke(psi, w3)
        if (.not. present(w1) .and. .not. present(w2)) then
          hpsi = hpsi + w3
        endif
      else
        call compute_angular_ke(psi, hpsi_add=.true.)
      endif
      
      ! Potential energy (local operation)
      if (present(w4)) then
        call compute_potential(psi, w4)
        if (.not. present(w1) .and. .not. present(w2) .and. .not. present(w3)) then
          hpsi = hpsi + w4
        endif
      else
        call compute_potential(psi, hpsi_add=.true.)
      endif

      ! Sum all components if individual terms were requested
      if (present(w1) .and. present(w2) .and. present(w3) .and. present(w4)) then
        !$OMP PARALLEL DO PRIVATE(i,j,k1) SCHEDULE(STATIC)
        do i = 1, nx_local
          do j = 1, ny_local
            do k1 = 1, ng_local
              hpsi(k1,j,i) = w1(k1,j,i) + w2(k1,j,i) + w3(k1,j,i) + w4(k1,j,i)
            enddo
          enddo
        enddo
        !$OMP END PARALLEL DO
      endif

      contains
      
      subroutine compute_angular_ke(psi_in, w3_out, hpsi_add)
        complex*16, intent(in) :: psi_in(:,:,:)
        complex*16, intent(out), optional :: w3_out(:,:,:)
        logical, intent(in), optional :: hpsi_add
        logical :: add_to_hpsi
        integer :: ii, jj, kk1, kk2
        
        add_to_hpsi = .false.
        if (present(hpsi_add)) add_to_hpsi = hpsi_add
        
        if (present(w3_out)) then
          w3_out = (0.d0,0.d0)
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk1,kk2) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk1 = 1, ng_local
                do kk2 = 1, ng_local
                  w3_out(kk1,jj,ii) = w3_out(kk1,jj,ii) + &
                    dvrq1(kk2,kk1,ii)*psi_in(kk2,jj,ii) + &
                    dvrq2(kk2,kk1,jj)*psi_in(kk2,jj,ii)
                enddo
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
        elseif (add_to_hpsi) then
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk1,kk2) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk1 = 1, ng_local
                do kk2 = 1, ng_local
                  hpsi(kk1,jj,ii) = hpsi(kk1,jj,ii) + &
                    dvrq1(kk2,kk1,ii)*psi_in(kk2,jj,ii) + &
                    dvrq2(kk2,kk1,jj)*psi_in(kk2,jj,ii)
                enddo
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
        endif
      end subroutine compute_angular_ke
      
      subroutine compute_potential(psi_in, w4_out, hpsi_add)
        complex*16, intent(in) :: psi_in(:,:,:)
        complex*16, intent(out), optional :: w4_out(:,:,:)
        logical, intent(in), optional :: hpsi_add
        logical :: add_to_hpsi
        integer :: ii, jj, kk
        
        add_to_hpsi = .false.
        if (present(hpsi_add)) add_to_hpsi = hpsi_add
        
        if (present(w4_out)) then
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk = 1, ng_local
                w4_out(kk,jj,ii) = v(kk,jj,ii)*psi_in(kk,jj,ii)
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
        elseif (add_to_hpsi) then
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk = 1, ng_local
                hpsi(kk,jj,ii) = hpsi(kk,jj,ii) + v(kk,jj,ii)*psi_in(kk,jj,ii)
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
        endif
      end subroutine compute_potential

      end subroutine hsi 

!------------------------------------------------------------
      subroutine ke_parallel()
      real*8  :: dk,t1,t2,t3,t4,t5,q1kemax_local,q2kemax_local,q3kemax_local
      real*8  :: q1kemax_global,q2kemax_global,q3kemax_global
      integer :: i,j,k1,k2,l,ii,jj
      
      ! Allocate local kinetic energy arrays
      if (.not. allocated(q1kin)) then
        allocate(q1kin(nx_local), q2kin(ny_local))
        allocate(q1c(nx_local), q2c(ny_local))
        allocate(q1k(nx_local), q2k(ny_local))
        allocate(dvrq1(ng_local,ng_local,nx_local))
        allocate(dvrq2(ng_local,ng_local,ny_local))
      endif
      
      ! Kinetic energy along R (local portion)
      dk = (2.d0*pi)/(dble(nx)*delq1)
      t1 = ((hcross**2)/(2.d0*reducm))
      
      !$OMP PARALLEL DO PRIVATE(ii,i) SCHEDULE(STATIC)
      do ii = 1, nx_local
        i = i_start + ii - 1  ! Global index
        if(i <= nx/2+1) then
          q1k(ii) = (dble(i-1))*dk
        else
          q1k(ii) = -(dble(nx-i+1))*dk
        endif
        q1kin(ii) = t1*q1k(ii)*q1k(ii)
      enddo
      !$OMP END PARALLEL DO
      q1kemax_local = maxval(q1kin)

      ! Kinetic energy along r (local portion)
      dk = (2.d0*pi)/(dble(ny)*delq2)
      t2 = ((hcross**2)/(2.d0*bcredm))
      
      !$OMP PARALLEL DO PRIVATE(jj,j) SCHEDULE(STATIC)
      do jj = 1, ny_local
        j = j_start + jj - 1  ! Global index
        if(j <= ny/2+1) then
          q2k(jj) = (dble(j-1))*dk
        else
          q2k(jj) = -(dble(ny-j+1))*dk
        endif
        q2kin(jj) = t2*q2k(jj)*q2k(jj)
      enddo
      !$OMP END PARALLEL DO
      q2kemax_local = maxval(q2kin)
      
      ! Angular kinetic energy (DVR)
      call tmatrx(ng,omega,ax,aw,u)
      
      !$OMP PARALLEL DO PRIVATE(ii,i) SCHEDULE(STATIC)
      do ii = 1, nx_local
        i = i_start + ii - 1  ! Global index
        q1c(ii) = t1/(q1(i)*q1(i))
      enddo
      !$OMP END PARALLEL DO
      
      !$OMP PARALLEL DO PRIVATE(jj,j) SCHEDULE(STATIC)
      do jj = 1, ny_local  
        j = j_start + jj - 1  ! Global index
        q2c(jj) = t2/(q2(j)*q2(j))
      enddo
      !$OMP END PARALLEL DO
     
      q3kemax_local = 0.d0
      t3 = dble(jcap*(jcap+1)-2.d0*omega*omega)
      
      !$OMP PARALLEL DO PRIVATE(ii,jj,k1,k2,l,t4,t5,i,j) &
      !$OMP REDUCTION(MAX:q3kemax_local) SCHEDULE(STATIC)
      do ii = 1, nx_local
        i = i_start + ii - 1
        do jj = 1, ny_local
          j = j_start + jj - 1
          do k1 = 1, ng_local
            do k2 = 1, ng_local
              dvrq1(k2,k1,ii) = 0.d0
              dvrq2(k2,k1,jj) = 0.d0
              do l = omega, ng-1
                t4 = (q1c(ii)*dble(l*(l+1))) + q1c(ii)*t3
                t5 = q2c(jj)*dble(l*(l+1))
                if(t4 > q3kemax_local) q3kemax_local = t4
                if(t5 > q3kemax_local) q3kemax_local = t5
                dvrq1(k2,k1,ii) = dvrq1(k2,k1,ii) + u(l,k2)*t4*u(l,k1)
                dvrq2(k2,k1,jj) = dvrq2(k2,k1,jj) + u(l,k2)*t5*u(l,k1)
              enddo
            enddo
          enddo
        enddo
      enddo
      !$OMP END PARALLEL DO

      ! Find global maxima
      call MPI_ALLREDUCE(q1kemax_local, q1kemax_global, 1, MPI_DOUBLE_PRECISION, &
                        MPI_MAX, mpi_comm, mpi_ierr)
      call MPI_ALLREDUCE(q2kemax_local, q2kemax_global, 1, MPI_DOUBLE_PRECISION, &
                        MPI_MAX, mpi_comm, mpi_ierr)
      call MPI_ALLREDUCE(q3kemax_local, q3kemax_global, 1, MPI_DOUBLE_PRECISION, &
                        MPI_MAX, mpi_comm, mpi_ierr)

      if (mpi_rank == 0) then
        write(8,*)
        write(8,'(" Max k.e along R (eV) = ",F9.6)') q1kemax_global
        write(8,'(" Max k.e along r (eV) = ",F9.6)') q2kemax_global
        write(8,'(" Max k.e along gamma (eV) = ",F19.6)') q3kemax_global
      endif

      end subroutine ke_parallel

!------------------------------------------------------------
      subroutine setup_mpi_types()
        implicit none
        integer :: sizes(3), subsizes(3), starts(3)
        
        ! Allocate communication buffers
        if (.not. allocated(fft_send_buf_x)) then
          allocate(fft_send_buf_x(ng_local*ny_local*nx_local))
          allocate(fft_recv_buf_x(ng_local*ny_local*nx_local))
          allocate(fft_send_buf_y(ng_local*ny_local*nx_local))
          allocate(fft_recv_buf_y(ng_local*ny_local*nx_local))
        endif
        
        ! Create MPI derived datatypes for efficient communication
        ! This is simplified - full implementation would need complex data layouts
        sizes = [ng, ny, nx]
        subsizes = [ng_local, ny_local, nx_local]
        starts = [k_start-1, j_start-1, i_start-1]
        
        call MPI_TYPE_CREATE_SUBARRAY(3, sizes, subsizes, starts, &
                                     MPI_ORDER_FORTRAN, MPI_DOUBLE_COMPLEX, &
                                     slice_type_x, mpi_ierr)
        call MPI_TYPE_COMMIT(slice_type_x, mpi_ierr)
        
        call MPI_TYPE_CREATE_SUBARRAY(3, sizes, subsizes, starts, &
                                     MPI_ORDER_FORTRAN, MPI_DOUBLE_COMPLEX, &
                                     slice_type_y, mpi_ierr)
        call MPI_TYPE_COMMIT(slice_type_y, mpi_ierr)
        
      end subroutine setup_mpi_types

!------------------------------------------------------------
      subroutine timestep(method) 
      implicit none
      character(*) :: method
  
      if(method=="so") then
        call timestep_so_parallel()
      else
        if (mpi_rank == 0) then
          print*," Method name ",method," is incorrect"
        endif
        call MPI_ABORT(mpi_comm, 1, mpi_ierr)
      endif

      end subroutine timestep

!------------------------------------------------------------
      subroutine timestep_so_parallel()
      implicit none
      integer :: i,j,k,k1,k2,l,ii,jj
      complex*16, allocatable :: w(:,:,:)
      complex*16, parameter :: img=(0.d0,1.d0) 
      real*8 :: t1,t2,t3
      logical, save :: first=.true.

      ! Initialize split-operator arrays on first call
      if(first) then
        if (.not. allocated(q1so)) then
          allocate(q1so(nx_local), q2so(ny_local))
          allocate(dvrq1so(ng_local, ng_local, nx_local))
          allocate(dvrq2so(ng_local, ng_local, ny_local))
          allocate(w(ng_local, ny_local, nx_local))
        endif
        
        if (mpi_rank == 0) then
          write(*,*) " Preparing split-operator arrays in parallel..."
        endif
        
        ! Kinetic energy evolution operators
        !$OMP PARALLEL DO PRIVATE(ii) SCHEDULE(STATIC)
        do ii = 1, nx_local
          q1so(ii) = cdexp((-img*dt*q1kin(ii))/(2.d0*hcross))
        enddo
        !$OMP END PARALLEL DO
        
        !$OMP PARALLEL DO PRIVATE(jj) SCHEDULE(STATIC)
        do jj = 1, ny_local
          q2so(jj) = cdexp((-img*dt*q2kin(jj))/(2.d0*hcross))
        enddo
        !$OMP END PARALLEL DO

        ! Angular evolution operators
        t1 = dble(jcap*(jcap+1)-2.d0*omega*omega)
        !$OMP PARALLEL DO PRIVATE(ii,jj,k1,k2,l,t2,t3,i,j) SCHEDULE(STATIC)
        do ii = 1, nx_local
          i = i_start + ii - 1
          do jj = 1, ny_local
            j = j_start + jj - 1
            do k1 = 1, ng_local
              do k2 = 1, ng_local
                dvrq1so(k2,k1,ii) = (0.d0,0.d0)
                dvrq2so(k2,k1,jj) = (0.d0,0.d0)
                do l = omega, ng-1
                  t2 = (q1c(ii)*dble(l*(l+1))) + q1c(ii)*t1
                  t3 = q2c(jj)*dble(l*(l+1))
                  dvrq1so(k2,k1,ii) = dvrq1so(k2,k1,ii) + &
                       u(l,k2)*cdexp((-img*dt*t2)/hcross)*u(l,k1)
                  dvrq2so(k2,k1,jj) = dvrq2so(k2,k1,jj) + &
                       u(l,k2)*cdexp((-img*dt*t3)/hcross)*u(l,k1)
                enddo
              enddo
            enddo
          enddo
        enddo
        !$OMP END PARALLEL DO
     
        first = .false.
      endif

      ! Split-operator time step: U = e^{-iVdt/2h} e^{-iTdt/h} e^{-iVdt/2h}
      
      ! First half potential step
      !$OMP PARALLEL DO PRIVATE(ii,jj,k) SCHEDULE(STATIC)  
      do ii = 1, nx_local
        do jj = 1, ny_local
          do k = 1, ng_local
            psi0(k,jj,ii) = vso(k,jj,ii)*psi0(k,jj,ii)
          enddo
        enddo
      enddo
      !$OMP END PARALLEL DO
        
      ! Kinetic energy steps (require communication for FFT)
      call tcapr_parallel(psi0, q1so)
      call tsmlr_parallel(psi0, q2so)
   
      ! Angular kinetic energy step (local DVR operations)
      ! R part
      w = (0.d0,0.d0)
      !$OMP PARALLEL DO PRIVATE(ii,jj,k1,k2) SCHEDULE(STATIC)
      do ii = 1, nx_local
        do jj = 1, ny_local
          do k1 = 1, ng_local
            do k2 = 1, ng_local
              w(k1,jj,ii) = w(k1,jj,ii) + dvrq1so(k2,k1,ii)*psi0(k2,jj,ii)
            enddo
          enddo
        enddo
      enddo
      !$OMP END PARALLEL DO
      psi0 = w
      
      ! r part
      w = (0.d0,0.d0)
      !$OMP PARALLEL DO PRIVATE(ii,jj,k1,k2) SCHEDULE(STATIC)
      do ii = 1, nx_local
        do jj = 1, ny_local
          do k1 = 1, ng_local
            do k2 = 1, ng_local
              w(k1,jj,ii) = w(k1,jj,ii) + dvrq2so(k2,k1,jj)*psi0(k2,jj,ii)
            enddo
          enddo
        enddo
      enddo
      !$OMP END PARALLEL DO
      psi0 = w

      ! Remaining kinetic energy steps
      call tsmlr_parallel(psi0, q2so)
      call tcapr_parallel(psi0, q1so)
      
      ! Final half potential step
      !$OMP PARALLEL DO PRIVATE(ii,jj,k) SCHEDULE(STATIC)
      do ii = 1, nx_local
        do jj = 1, ny_local
          do k = 1, ng_local
            psi0(k,jj,ii) = vso(k,jj,ii)*psi0(k,jj,ii)
          enddo
        enddo
      enddo
      !$OMP END PARALLEL DO
     
      end subroutine timestep_so_parallel
         
!------------------------------------------------------------
      subroutine tcapr_parallel(psi, opr, result_psi)
      use global
      implicit none
      complex*16, intent(inout) :: psi(:,:,:)  ! (ng_local, ny_local, nx_local)
      complex*16, intent(in) :: opr(:)  ! (nx_local) - operator in momentum space
      complex*16, intent(inout), optional :: result_psi(:,:,:)
      integer :: i,j,k,ii,jj,kk
      complex*16, allocatable :: temp_slice(:)
      logical :: accumulate
      
      accumulate = present(result_psi)
      
      if (.not. allocated(temp_slice)) then
        allocate(temp_slice(nx))
      endif
      
      ! This is a simplified parallel FFT implementation
      ! In practice, you'd need sophisticated algorithms like FFTW-MPI
      ! or P3DFFT for optimal performance on distributed memory systems
      
      ! For now, we implement a basic approach:
      ! 1. Each process does local FFTs on its pencils
      ! 2. Communication handled through gather/scatter operations
      
      !$OMP PARALLEL DO PRIVATE(jj,kk,temp_slice,ii,i) SCHEDULE(DYNAMIC)
      do jj = 1, ny_local
        do kk = 1, ng_local
          
          ! Gather full x-direction data for this (y,z) pencil
          temp_slice = (0.d0, 0.d0)
          do ii = 1, nx_local
            temp_slice(i_start + ii - 1) = psi(kk,jj,ii)
          enddo
          
          ! Allreduce to get complete pencil on all processes
          call MPI_ALLREDUCE(MPI_IN_PLACE, temp_slice, nx, MPI_DOUBLE_COMPLEX, &
                           MPI_SUM, mpi_comm, mpi_ierr)
          
          ! Forward FFT
          call fft(temp_slice, nx, 1)
          
          ! Apply operator in momentum space  
          do i = 1, nx
            if (i <= nx/2+1) then
              temp_slice(i) = temp_slice(i) * cdexp((-img*dt*opr_global(i))/(2.d0*hcross))
            else
              temp_slice(i) = temp_slice(i) * cdexp((-img*dt*opr_global(i))/(2.d0*hcross))
            endif
          enddo
          
          ! Inverse FFT
          call fft(temp_slice, nx, -1)
          temp_slice = temp_slice / dble(nx)
          
          ! Extract local portion
          do ii = 1, nx_local
            i = i_start + ii - 1
            if (accumulate) then
              result_psi(kk,jj,ii) = result_psi(kk,jj,ii) + temp_slice(i)
            else
              psi(kk,jj,ii) = temp_slice(i)
            endif
          enddo
          
        enddo
      enddo
      !$OMP END PARALLEL DO

      contains
      
      function opr_global(i) result(op_val)
        integer, intent(in) :: i
        complex*16 :: op_val
        integer :: local_i
        
        ! Find which process owns this global index
        if (i >= i_start .and. i <= i_end) then
          local_i = i - i_start + 1
          op_val = opr(local_i)
        else
          ! This is a simplification - in practice you'd communicate this
          op_val = (0.d0, 0.d0)
        endif
      end function opr_global

      end subroutine tcapr_parallel
      
!------------------------------------------------------------
      subroutine tsmlr_parallel(psi, opr, result_psi)
      use global
      implicit none
      complex*16, intent(inout) :: psi(:,:,:)  ! (ng_local, ny_local, nx_local)
      complex*16, intent(in) :: opr(:)  ! (ny_local) - operator in momentum space
      complex*16, intent(inout), optional :: result_psi(:,:,:)
      integer :: i,j,k,ii,jj,kk
      complex*16, allocatable :: temp_slice(:)
      logical :: accumulate
      
      accumulate = present(result_psi)
      
      if (.not. allocated(temp_slice)) then
        allocate(temp_slice(ny))
      endif

      !$OMP PARALLEL DO PRIVATE(ii,kk,temp_slice,jj,j) SCHEDULE(DYNAMIC)
      do ii = 1, nx_local
        do kk = 1, ng_local
          
          ! Gather full y-direction data for this (x,z) pencil
          temp_slice = (0.d0, 0.d0)
          do jj = 1, ny_local
            temp_slice(j_start + jj - 1) = psi(kk,jj,ii)
          enddo
          
          ! Allreduce to get complete pencil
          call MPI_ALLREDUCE(MPI_IN_PLACE, temp_slice, ny, MPI_DOUBLE_COMPLEX, &
                           MPI_SUM, mpi_comm, mpi_ierr)
          
          ! Forward FFT
          call fft(temp_slice, ny, 1)
          
          ! Apply operator in momentum space
          do j = 1, ny
            if (j <= ny/2+1) then
              temp_slice(j) = temp_slice(j) * cdexp((-img*dt*opr_global_y(j))/(2.d0*hcross))
            else
              temp_slice(j) = temp_slice(j) * cdexp((-img*dt*opr_global_y(j))/(2.d0*hcross))
            endif
          enddo
          
          ! Inverse FFT
          call fft(temp_slice, ny, -1)
          temp_slice = temp_slice / dble(ny)
          
          ! Extract local portion
          do jj = 1, ny_local
            j = j_start + jj - 1
            if (accumulate) then
              result_psi(kk,jj,ii) = result_psi(kk,jj,ii) + temp_slice(j)
            else
              psi(kk,jj,ii) = temp_slice(j)
            endif
          enddo
          
        enddo
      enddo
      !$OMP END PARALLEL DO

      contains
      
      function opr_global_y(j) result(op_val)
        integer, intent(in) :: j
        complex*16 :: op_val
        integer :: local_j
        
        if (j >= j_start .and. j <= j_end) then
          local_j = j - j_start + 1
          op_val = opr(local_j)
        else
          op_val = (0.d0, 0.d0)
        endif
      end function opr_global_y

      end subroutine tsmlr_parallel

!------------------------------------------------------------
      subroutine cleanup_hpsi()
        implicit none
        
        if (allocated(q1kin)) deallocate(q1kin)
        if (allocated(q2kin)) deallocate(q2kin)
        if (allocated(q1c)) deallocate(q1c)
        if (allocated(q2c)) deallocate(q2c)
        if (allocated(q1k)) deallocate(q1k)
        if (allocated(q2k)) deallocate(q2k)
        if (allocated(dvrq1)) deallocate(dvrq1)
        if (allocated(dvrq2)) deallocate(dvrq2)
        if (allocated(q1so)) deallocate(q1so)
        if (allocated(q2so)) deallocate(q2so)
        if (allocated(dvrq1so)) deallocate(dvrq1so)
        if (allocated(dvrq2so)) deallocate(dvrq2so)
        if (allocated(fft_send_buf_x)) deallocate(fft_send_buf_x)
        if (allocated(fft_recv_buf_x)) deallocate(fft_recv_buf_x)
        if (allocated(fft_send_buf_y)) deallocate(fft_send_buf_y)
        if (allocated(fft_recv_buf_y)) deallocate(fft_recv_buf_y)
        
        ! Free MPI datatypes
        if (slice_type_x /= MPI_DATATYPE_NULL) then
          call MPI_TYPE_FREE(slice_type_x, mpi_ierr)
        endif
        if (slice_type_y /= MPI_DATATYPE_NULL) then
          call MPI_TYPE_FREE(slice_type_y, mpi_ierr)
        endif
        
      end subroutine cleanup_hpsi

!------------------------------------------------------------
! Alternative FFT implementations for better parallel performance
!------------------------------------------------------------

      subroutine tcapr_parallel_v2(psi, opr, result_psi)
        ! More sophisticated parallel FFT using transpose method
        use global
        implicit none
        complex*16, intent(inout) :: psi(:,:,:)
        complex*16, intent(in) :: opr(:)
        complex*16, intent(inout), optional :: result_psi(:,:,:)
        
        complex*16, allocatable :: work_array(:,:,:)
        complex*16, allocatable :: transposed(:,:,:)  ! (nx, ng_local, ny_local)
        integer :: i, j, k, ierr
        logical :: accumulate
        
        accumulate = present(result_psi)
        
        ! Allocate work arrays
        allocate(work_array(ng_local, ny_local, nx_local))
        allocate(transposed(nx, ng_local, ny_local))
        
        work_array = psi
        
        ! Step 1: Transpose data for contiguous access along x-direction
        call transpose_xyz_to_xzy(work_array, transposed)
        
        ! Step 2: Perform FFTs along x-direction (now contiguous)
        !$OMP PARALLEL DO PRIVATE(j,k) SCHEDULE(STATIC)
        do j = 1, ng_local
          do k = 1, ny_local
            call fft(transposed(:,j,k), nx, 1)
            
            ! Apply operator
            transposed(:,j,k) = transposed(:,j,k) * opr_distributed(:)
            
            ! Inverse FFT
            call fft(transposed(:,j,k), nx, -1)
            transposed(:,j,k) = transposed(:,j,k) / dble(nx)
          enddo
        enddo
        !$OMP END PARALLEL DO
        
        ! Step 3: Transpose back
        call transpose_xzy_to_xyz(transposed, work_array)
        
        ! Step 4: Store result
        if (accumulate) then
          result_psi = result_psi + work_array
        else
          psi = work_array
        endif
        
        deallocate(work_array, transposed)
        
      contains
      
        function opr_distributed(i) result(op_val)
          integer, intent(in) :: i
          complex*16 :: op_val
          ! This would need proper implementation based on decomposition
          op_val = (1.d0, 0.d0)  ! Placeholder
        end function
        
        subroutine transpose_xyz_to_xzy(in_array, out_array)
          complex*16, intent(in) :: in_array(:,:,:)   ! (ng_local, ny_local, nx_local)
          complex*16, intent(out) :: out_array(:,:,:)  ! (nx, ng_local, ny_local)
          integer :: ii, jj, kk
          
          ! This is a simplified version - real implementation would need
          # MPI_ALLTOALL or similar for distributed transpose
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk = 1, ng_local
                ! This mapping is simplified and may not be correct for all cases
                out_array(i_start+ii-1, kk, jj) = in_array(kk, jj, ii)
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
          
        end subroutine transpose_xyz_to_xzy
        
        subroutine transpose_xzy_to_xyz(in_array, out_array)
          complex*16, intent(in) :: in_array(:,:,:)   ! (nx, ng_local, ny_local)
          complex*16, intent(out) :: out_array(:,:,:)  ! (ng_local, ny_local, nx_local)
          integer :: ii, jj, kk
          
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk = 1, ng_local
                out_array(kk, jj, ii) = in_array(i_start+ii-1, kk, jj)
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
          
        end subroutine transpose_xzy_to_xyz
        
      end subroutine tcapr_parallel_v2

!------------------------------------------------------------
! Specialized routines for better performance
!------------------------------------------------------------

      subroutine apply_kinetic_energy_R(psi, result_accumulate)
        ! Direct application of R kinetic energy without FFT for testing
        complex*16, intent(in) :: psi(:,:,:)
        logical, intent(in), optional :: result_accumulate
        complex*16, allocatable :: temp_psi(:,:,:)
        logical :: accumulate
        integer :: ii, jj, kk
        
        accumulate = .false.
        if (present(result_accumulate)) accumulate = result_accumulate
        
        allocate(temp_psi(ng_local, ny_local, nx_local))
        temp_psi = psi
        
        ! Apply operator (simplified finite difference approximation)
        call tcapr_parallel(temp_psi, q1so)
        
        if (accumulate) then
          !$OMP PARALLEL DO PRIVATE(ii,jj,kk) SCHEDULE(STATIC)
          do ii = 1, nx_local
            do jj = 1, ny_local
              do kk = 1, ng_local
                psi0(kk,jj,ii) = psi0(kk,jj,ii) + temp_psi(kk,jj,ii)
              enddo
            enddo
          enddo
          !$OMP END PARALLEL DO
        else
          psi0 = temp_psi
        endif
        
        deallocate(temp_psi)
        
      end subroutine apply_kinetic_energy_R

!------------------------------------------------------------
      
      end module hpsi
