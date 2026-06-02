PROGRAM MacCormack_Burgers_Riemann
  IMPLICIT NONE
  INTEGER, PARAMETER :: IO = 12
  INTEGER :: NX, NT, I, J
  REAL(8), ALLOCATABLE :: U(:), UN(:), X(:), Ut(:)
  REAL(8) :: L, H, CFL, DT, T, TIME, UMAX
  REAL(8) :: uL, uM1, uM2, uR, x1, x2, x3, s1, s2
  CHARACTER(1) :: dummy

  ! ----- Входные данные -----
  OPEN(IO, FILE='Input.txt')
  READ(IO,*) L
  READ(IO,*) NX
  READ(IO,*) NT
  READ(IO,*) CFL
  CLOSE(IO)

  ALLOCATE(U(0:NX+1), UN(0:NX+1), X(0:NX+1), Ut(0:NX+1))

  H = L / (NX - 1)
  UMAX = 3.0d0
  DT = CFL * H / UMAX
  TIME = NT * DT

  WRITE(*,*) 'L =', L, ' H =', H, ' NX =', NX
  WRITE(*,*) 'CFL =', CFL, ' DT =', DT, ' TIME =', TIME
  WRITE(*,*) 'Нажмите Enter для продолжения...'
  READ(*,*) dummy

  X(0) = 0.0d0
  DO I = 1, NX+1
     X(I) = X(I-1) + H
  END DO

  ! ----- Начальное условие (ступенька) -----
  uL = 3.0d0; uM1 = 1.0d0; uM2 = 2.0d0; uR = 3.0d0
  x1 = 0.2d0; x2 = 0.4d0; x3 = 0.6d0
  DO I = 0, NX+1
     IF (X(I) <= x1) THEN
        U(I) = uL
     ELSE IF (X(I) <= x2) THEN
        U(I) = uM1
     ELSE IF (X(I) <= x3) THEN
        U(I) = uM2
     ELSE
        U(I) = uR
     END IF
  END DO

  ! ----- Схема Маккормака (предиктор: вперёд, корректор: назад) -----
  T = 0.0d0
  DO J = 1, NT
     U(0)   = U(NX-1)
     U(NX+1)= U(2)

     DO I = 1, NX
        Ut(I) = U(I) - (DT/H) * (0.5d0*U(I+1)**2 - 0.5d0*U(I)**2)
     END DO
     Ut(0)   = Ut(NX-1)
     Ut(NX+1)= Ut(2)

     DO I = 1, NX
        UN(I) = 0.5d0*(U(I) + Ut(I)) - 0.5d0*(DT/H) * (0.5d0*Ut(I)**2 - 0.5d0*Ut(I-1)**2)
     END DO

     UN(0)   = UN(NX-1)
     UN(NX+1)= UN(2)
     U(:)    = UN(:)
     T = T + DT
  END DO

  ! ----- Вывод результатов -----
  OPEN(IO, FILE='Res.dat')
  WRITE(IO, '(A)') '#          x                 numerical              exact'
  DO I = 1, NX
     WRITE(IO, '(3ES18.8)') X(I), U(I), EXACT_SOLUTION(X(I), TIME)
  END DO
  CLOSE(IO)

  WRITE(*,*) 'Результат записан в файл Res.dat'
  DEALLOCATE(U, UN, X, Ut)

CONTAINS

  FUNCTION EXACT_SOLUTION(x, t) RESULT(u_ex)
    REAL(8), INTENT(IN) :: x, t
    REAL(8) :: u_ex
    REAL(8) :: uL, uM1, uM2, uR, s1, s2, x1, x2, x3

    uL = 3.0d0; uM1 = 1.0d0; uM2 = 2.0d0; uR = 3.0d0
    x1 = 0.2d0; x2 = 0.4d0; x3 = 0.6d0
    s1 = 0.5d0 * (uM1 + uM2)   ! 1.5
    s2 = 0.5d0 * (uM2 + uR)    ! 2.5

    IF (t <= 1.0d-12) THEN
       IF (x < x1) THEN
          u_ex = uL
       ELSE IF (x < x2) THEN
          u_ex = uM1
       ELSE IF (x < x3) THEN
          u_ex = uM2
       ELSE
          u_ex = uR
       END IF
    ELSE
       IF (x < x2 + s1 * t) THEN
          IF (x < x1 + uL * t) THEN
             u_ex = uL
          ELSE IF (x < x1 + uM1 * t) THEN
             u_ex = (x - x1) / t
          ELSE
             u_ex = uM1
          END IF
       ELSE
          IF (x < x3 + s2 * t) THEN
             u_ex = uM2
          ELSE
             u_ex = uR
          END IF
       END IF
    END IF
  END FUNCTION EXACT_SOLUTION

END PROGRAM MacCormack_Burgers_Riemann
