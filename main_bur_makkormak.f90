Program MacCormack_Burgers
  Implicit none
  INTEGER, parameter:: IO = 12
  INTEGER NX, NT, I, J, m
  REAL(8), ALLOCATABLE :: U(:), UN(:), X(:), U_tilde(:)
  REAL(8) L, h, CFL, dt, t, Time
  REAL(8) C, C0, C1, pi, k
  CHARACTER(1) :: dummy

  OPEN(IO, FILE='Input.txt')
  READ(IO,*) L
  READ(IO,*) m
  READ(IO,*) C
  READ(IO,*) C0, C1
  READ(IO,*) NX
  READ(IO,*) NT
  READ(IO,*) CFL
  CLOSE(IO)

  ALLOCATE(U(0:NX+1), UN(0:NX+1), X(0:NX+1), U_tilde(0:NX+1))

  pi = 3.14159265359d0
  k = m * pi / L
  h = L / dble(NX-1)
  dt = CFL * h / (C0+C1)
  Time = NT * dt

  WRITE(*,*) 'L=', L, ' h=', h, ' NX=', NX
  WRITE(*,*) 'CFL=', CFL,  ' dt=', dt, ' Time=', Time
  READ(*,*) dummy

  X(0) = -h
  DO I = 1, NX+1
     X(I) = X(I-1) + h
  END DO

  DO I = 0, NX+1
     U(I) = C0 + C1 * sin(k * X(I))
  END DO

  t = 0.0d0
  DO J = 1, NT
     U(0)    = U(NX-1)
     U(NX+1) = U(2)
     DO I = 1, NX
        U_tilde(I) = U(I) - dt/h * ( 0.5d0*U(I+1)**2 - 0.5d0*U(I)**2 )
     END DO
     U_tilde(0)    = U_tilde(NX-1)
     U_tilde(NX+1) = U_tilde(2)
     DO I = 1, NX
        UN(I) = 0.5d0*(U(I) + U_tilde(I)) - 0.25d0*(dt/h) * ( U_tilde(I)**2 - U_tilde(I-1)**2 )
     END DO

     UN(0)    = UN(NX-1)
     UN(NX+1) = UN(2)
     U(:)     = UN(:)
     t        = t + dt
  OPEN(IO, FILE='Res.dat', STATUS='UNKNOWN', IOSTAT=I)
  IF (I /= 0) THEN
     STOP
  END IF
  DO I = 1, NX
     WRITE(IO, '(2ES14.6)') X(I), U(I)
  END DO
  CLOSE(IO)
end do
END PROGRAM MacCormack_Burgers
