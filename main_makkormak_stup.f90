PROGRAM MacCormack_Periodic
  IMPLICIT NONE
  INTEGER, PARAMETER :: IO = 12
  INTEGER :: NX, NT, I, J
  REAL(8), ALLOCATABLE :: U(:), UN(:), X(:), U_tilde(:)
  REAL(8) :: L, h, CFL, dt, t, Time, C
  REAL(8) :: uL, uM1, uM2, uR, x1, x2, x3

  OPEN(IO, FILE='Input.txt')
  READ(IO,*) L
  READ(IO,*)
  READ(IO,*) C
  READ(IO,*)
  READ(IO,*) NX
  READ(IO,*) NT
  READ(IO,*) CFL
  CLOSE(IO)

  ALLOCATE(U(0:NX+1), UN(0:NX+1), X(0:NX+1), U_tilde(0:NX+1))

  h = L / (NX - 1)
  dt = CFL * h / C
  Time = NT * dt

  WRITE(*,*) 'L =', L, ' h =', h, ' NX =', NX
  WRITE(*,*) 'CFL =', CFL, ' dt =', dt, ' Time =', Time

  X(1) = 0.0d0
  DO I = 2, NX
     X(I) = X(I-1) + h
  END DO
  X(0) = -h
  X(NX+1) = L + h

  CALL InitCondition(U, NX, X)

  t = 0.0d0
  DO J = 1, NT
     U(0) = U(NX)
     U(NX+1) = U(1)

     DO I = 1, NX
        U_tilde(I) = U(I) - CFL * (U(I) - U(I-1))
     END DO
     U_tilde(0) = U_tilde(NX)
     U_tilde(NX+1) = U_tilde(1)

     DO I = 1, NX
        UN(I) = 0.5d0 * (U(I) + U_tilde(I)) - 0.5d0 * CFL * (U_tilde(I+1) - U_tilde(I))
     END DO

     U(:) = UN(:)
     t = t + dt
  END DO

  OPEN(IO, FILE='Res.dat')
  WRITE(IO, '(A)') '#          x                 u_num'
  DO I = 1, NX
     WRITE(IO, '(2ES18.8)') X(I), U(I)
  END DO
  CLOSE(IO)

  DEALLOCATE(U, UN, X, U_tilde)

CONTAINS


  SUBROUTINE InitCondition(U, NX, X)
    INTEGER, INTENT(IN) :: NX
    REAL(8), INTENT(OUT) :: U(0:NX+1)
    REAL(8), INTENT(IN)  :: X(0:NX+1)
    INTEGER :: i
    REAL(8) :: x1, x2, x3
    x1 = 0.2d0; x2 = 0.4d0; x3 = 0.6d0

    DO i = 1, NX
       IF (X(i) <= x1) THEN
          U(i) = 3.0d0
       ELSE IF (X(i) <= x2) THEN
          U(i) = 1.0d0
       ELSE IF (X(i) <= x3) THEN
          U(i) = 2.0d0
       ELSE
          U(i) = 3.0d0
       END IF
    END DO

    U(0) = U(NX)
    U(NX+1) = U(1)
  END SUBROUTINE InitCondition

END PROGRAM MacCormack_Periodic
