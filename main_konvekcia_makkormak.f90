Program MacCormack_Advection
      Implicit none
      INTEGER, parameter:: IO = 12
      INTEGER NX,NT,I,J,m
      REAL(8),ALLOCATABLE :: U(:),UN(:),X(:),u_final(:),U_exact(:),U_an(:),U_tilde(:)
      REAL(8) L,h,CFL,dt,t,Time
      REAL(8) C, C0, C1, pi, k, theta
      REAL(8) :: g_abs, phi, amp, phase_total
      COMPLEX(8) :: z, tilde_g, g_complex

!----------------------- Initial condition -----------------
      WRITE(*,*) 'Read input file'
      OPEN(IO,FILE='Input.txt')
      READ(IO,*) L
      READ(IO,*) m
      READ(IO,*) C
      READ(IO,*) C0, C1
      READ(IO,*) NX
      READ(IO,*) NT
      READ(IO,*) CFL
      CLOSE(IO)

      ALLOCATE(U(0:NX+1), UN(0:NX+1), X(0:NX+1), u_final(0:NX+1))
      ALLOCATE(U_exact(0:NX+1), U_an(0:NX+1), U_tilde(0:NX+1))

      pi = 3.14159265359d0
      k = m * pi / L
      h = L / dble(NX-1)
      dt = CFL * h / C
      Time = NT * dt

      WRITE(*,*) ' L=',L, ' h=', h, ' NX=', NX
      WRITE(*,*) 'CFL=', CFL, ' dt=', dt, ' Time=', Time, ' NT=', NT
      pause

      X(0) = 0.0d0
      DO I = 1, NX+1
         X(I) = X(I-1) + h
      END DO

! ---------------------- Boundary conditions -----------------
      DO I = 0, NX+1
         U(I) = C0 + C1 * sin(k * X(I))
      END DO

      theta = k * h
      z = DCMPLX(dcos(theta), dsin(theta))           ! z = exp(i*k*h)

      tilde_g = 1.0d0 + CFL - CFL * z
      g_complex = 0.5d0 + tilde_g * (0.5d0 - 0.5d0*CFL) + (0.5d0*CFL) * (tilde_g / z)

      g_abs = abs(g_complex)
      phi   = atan2(aimag(g_complex), real(g_complex))

      amp         = g_abs ** NT
      phase_total = phi * NT

      WRITE(*,*) ' |g|  = ', g_abs
      WRITE(*,*) ' phi = ', phi
      WRITE(*,*) ' A = ', amp, '  total phase = ', phase_total

      t = 0.0d0
      DO J = 1, NT
         U(0)    = U(NX-1)
         U(NX+1) = U(2)

         DO I = 1, NX
            U_tilde(I) = U(I) - CFL * (U(I+1) - U(I))
         END DO
         U_tilde(0)    = U_tilde(NX-1)
         U_tilde(NX+1) = U_tilde(2)

         DO I = 1, NX
            UN(I) = 0.5d0*(U(I) + U_tilde(I)) - 0.5d0*CFL*(U_tilde(I) - U_tilde(I-1))
         END DO

         UN(0)    = UN(NX-1)
         UN(NX+1) = UN(2)
         U(:)     = UN(:)
         t        = t + dt
      END DO
      u_final(:) = U(:)

      DO I = 0, NX+1
         U_exact(I) = C0 + C1 * sin(k * (X(I) - C * Time))
         U_an(I)    = C0 + C1 * amp * sin(k * X(I) + phase_total)
      END DO
      OPEN(IO,FILE='Res.dat')
      DO I = 1, NX
         WRITE(IO, '(4ES14.6)') X(I), u_final(I), U_exact(I), U_an(I)
      END DO
      CLOSE(IO)

      End program
