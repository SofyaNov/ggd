Program Pr
  Implicit none
  INTEGER, parameter:: IO = 12
  INTEGER NX, NT, I, J
  REAL(8),ALLOCATABLE :: U(:),UN(:),X(:)
  REAL(8) L, h, CFL, dt, t, Time, C

  OPEN(IO,FILE='Input.txt')
  READ(IO,*) L
  READ(IO,*)
  READ(IO,*) C
  READ(IO,*)
  READ(IO,*) NX
  READ(IO,*) NT
  READ(IO,*) CFL
  CLOSE(IO)

  ALLOCATE(U(0:NX+1), UN(0:NX+1), X(0:NX+1))

  h = L / (NX-1)
  dt = CFL * h / C
  Time = NT * dt

  X(1) = 0.0d0
  DO I = 2, NX
     X(I) = X(I-1) + h
  END DO
  X(0) = -h
  X(NX+1) = L + h

  CALL InitValue(U, NX, X)


  t = 0.0d0
  DO J = 1, NT
     U(0) = U(NX)
     U(NX+1) = U(1)

     DO I = 1, NX
        UN(I) = U(I) - CFL * (U(I) - U(I-1))
     END DO

     U(:) = UN(:)
     t = t + dt
  END DO

  OPEN(IO,FILE='Res.dat')
  DO I = 1, NX
     WRITE(IO, '(2ES14.6)') X(I), U(I)
  END DO
  CLOSE(IO)

Contains

  Subroutine InitValue(U, NX, X)
    Integer, Intent(In) :: NX
    Real(8), Intent(Out) :: U(0:NX+1)
    Real(8), Intent(In) :: X(0:NX+1)
    Integer :: i
    Do i = 1, NX
       if (X(i) <= 0.2d0) then
          U(i) = 3.0d0
       else if (X(i) <= 0.4d0) then
          U(i) = 1.0d0
       else if (X(i) <= 0.6d0) then
          U(i) = 2.0d0
       else
          U(i) = 3.0d0
       end if
    End Do
    U(0) = U(NX)
    U(NX+1) = U(1)
  End Subroutine InitValue

End Program Pr
