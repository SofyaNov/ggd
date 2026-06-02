Program Pr
      Implicit none
      INTEGER, parameter:: IO = 12
      INTEGER NX,NT,I,J,m, ISCHEME
      REAL(8),ALLOCATABLE :: U(:),UN(:),X(:), u_final(:), U_exact(:), U_an(:)
      REAL(8) L,h,CFL,dt,t,Time
      REAL(8) C, C0, C1, pi, k
      REAL(8) :: theta, real_g, imag_g, g_abs, phi, amp, phase_total

      WRITE(*,*) 'Read input file'
      OPEN(IO,FILE='Input.txt')
      READ(IO,*) L
      READ(IO,*) m
      READ(IO,*) C
      READ(IO,*) C0, C1
      READ(IO,*) NX
      READ(IO,*) NT
      READ(IO,*) CFL
      READ(IO,*) ISCHEME
      CLOSE(IO)

      ALLOCATE(U(0:NX+1),UN(0:NX+1),X(0:NX+1),u_final(0:NX+1))
      ALLOCATE(U_exact(0:NX+1), U_an(0:NX+1))

      pi=3.14159265359d0
      k = m * pi / L
      h = L / dble(NX-1)
      dt = CFL * h / C
      Time = NT * dt

      WRITE(*,*) 'L=',L, 'h=', h, 'NX=', NX
      WRITE(*,*) 'CFL=', CFL, 'dt=', dt, 'Time=', Time, 'NT=', NT
      pause

      X(0) = 0.0d0
      DO I=1, NX+1
         X(I)=X(I-1)+h
      END DO

      U(:)=0.0d0
      UN(:)=0.0d0

!----------------------- Initial condition -----------------
      DO I = 0, NX+1
         U(I) = C0 + C1 * sin(k*X(I))
      END DO

! ---------------------- Boundary conditions -----------------
      U(0) = U(NX-1)
      U(NX+1) = U(2)

      theta = k * h
      real_g = 1.0d0 - CFL + CFL * dcos(theta)
      imag_g = -CFL * dsin(theta)
      g_abs = dsqrt(real_g**2 + imag_g**2)
      phi = datan2(imag_g, real_g)
      amp = g_abs ** NT
      phase_total = phi * NT

      WRITE(*,*) 'g =', g_abs
      WRITE(*,*) 'phase  =', phi
      WRITE(*,*) 'A =', amp, ' total phase =', phase_total

      T = 0.0d0
      DO j = 1, NT
         DO i = 1, NX
            UN(i) = U(i) - CFL * (U(i) - U(i-1))
         END DO
         UN(0) = UN(NX-1)
         UN(NX + 1) = UN(2)
         U(:) = UN(:)
         t = t + dt
      END DO
      u_final(:) = U(:)

!------------------------- Exact solutions -----------------
      DO I = 0, NX+1
         U_exact(I) = C0 + C1 * sin(k * (X(I) - C * Time))
         U_an(I)    = C0 + C1 * amp * sin(k * X(I) + phase_total)
      END DO

!------------------------- Output ------------------
      OPEN(IO,FILE='Res.dat')
      call Output(IO, NX, X, u_final, U_exact, U_an)
      CLOSE(IO)

      End program

!----------------------- Output subroutine -----------------
      subroutine Output(IO, NX, X, U_final, U_exact, U_an)
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: IO, NX
        REAL(8), INTENT(IN) :: X(0:NX+1), U_final(0:NX+1), U_exact(0:NX+1), U_an(0:NX+1)
        INTEGER :: I
        DO I = 1, NX
           WRITE(IO, '(4ES14.6)') X(I), U_final(I), U_exact(I), U_an(I)
        END DO
      end subroutine
