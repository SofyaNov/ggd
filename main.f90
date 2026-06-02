program GasFiltration
  implicit none

  integer, parameter :: IO = 12, MON = 13
  integer :: NX, NT, I, J, ISCHEME, N_mid
  integer :: iMon1, iMon2, iMon3
  real(8), allocatable :: p(:), p_new(:), x(:)
  real(8), allocatable :: p_init(:), p_mid(:), p_final(:)
  real(8), allocatable :: A_nodes(:), A_half(:)   !
  real(8), allocatable :: u_mon(:)
  real(8) :: L, h, VNM, dt, t, Time
  real(8) :: p0, pL, k, mu, A0, AL
  real(8) :: D_max, F_left, F_right
  real(8) :: x1, x2, x3
real(8), allocatable :: p_analytical(:)
real(8) :: Q_const, integral, integral_total
real(8) :: dpdx, u_an, u_num
  write(*,*) 'Read input file'
  open(IO, file='Input.txt')
  read(IO,*) L
  read(IO,*) NX
  read(IO,*) Time
  read(IO,*) VNM
  read(IO,*) p0, pL
  read(IO,*) k, mu
  read(IO,*) A0, AL, ISCHEME
  close(IO)

  allocate(p(1:NX), p_new(1:NX), x(1:NX))
  allocate(p_init(1:NX), p_mid(1:NX), p_final(1:NX))
  allocate(A_nodes(1:NX), A_half(1:NX-1))
  allocate(u_mon(3))
  allocate(p_analytical(Nx))

  h = L / (NX - 1)

  D_max = (k / mu) * max(p0, pL)
  dt = VNM * h**2 / D_max
  NT = int(Time / dt) + 1

  write(*,*) 'L=', L, 'h=', h, 'NX=', NX
  write(*,*) 'VNM=', VNM, 'dt=', dt, 'Time=', Time, 'NT=', NT
  pause

  x(1) = 0.0
  do I = 2, NX-1
    x(I) = x(I-1) + h
  end do
  x(NX) = L

  do I = 1, NX
    A_nodes(I) = A_func(x(I), A0, AL, L, ISCHEME)
  end do
  do I = 1, NX-1
    A_half(I) = A_func( (x(I) + x(I+1)) / 2.0, A0, AL, L, ISCHEME)
  end do

  p(:) = p0
  p(1)  = p0
  p(NX) = pL

  p_init(:) = p(:)

  iMon1 = nint(L/4.0 / h) + 1
  iMon2 = nint(L/2.0 / h) + 1
  iMon3 = nint(3.0*L/4.0 / h) + 1
  iMon1 = max(2, min(NX-1, iMon1))
  iMon2 = max(2, min(NX-1, iMon2))
  iMon3 = max(2, min(NX-1, iMon3))

  N_mid = NT / 2
  if (N_mid == 0) N_mid = 1

  open(MON, file='monitor.dat')
  write(MON, '(A)') '# time         p1            u1            p2            u2            p3            u3'

  t = 0.0
  do I = 1, NT
    p_new = p
    do J = 2, NX-1
      F_left = A_half(J-1) * (k/mu) * 0.5*(p(J-1)+p(J)) * (p(J) - p(J-1)) / h
      F_right = A_half(J) * (k/mu) * 0.5*(p(J)+p(J+1)) * (p(J+1) - p(J)) / h
      p_new(J) = p(J) + dt / A_nodes(J) * (F_right - F_left) / h
    end do
    p_new(1)  = p0
    p_new(NX) = pL
    p = p_new
    t = t + dt

    u_mon(1) = -(k/mu) * (p(iMon1+1) - p(iMon1-1)) / (2.0*h)
    u_mon(2) = -(k/mu) * (p(iMon2+1) - p(iMon2-1)) / (2.0*h)
    u_mon(3) = -(k/mu) * (p(iMon3+1) - p(iMon3-1)) / (2.0*h)

    write(MON, '(7ES14.6)') t, p(iMon1), u_mon(1), p(iMon2), u_mon(2), p(iMon3), u_mon(3)

    if (I == N_mid) then
      p_mid(:) = p(:)
    end if
  end do

  close(MON)


  p_final(:) = p(:)

integral_total = IntegrateInvA(L, x, A_nodes, NX, L)

Q_const = (pL**2 - p0**2) / (2.0 * integral_total)

do I = 1, NX
  integral = IntegrateInvA(x(I), x, A_nodes, NX, L)
  p_analytical(I) = sqrt(p0**2 + 2.0 * Q_const * integral)
end do

open(IO, file='analytical.dat')
write(IO, '(A)') '# x            p_analytical    u_analytical'
do I = 1, NX
  if (I == 1) then
    dpdx = (p_analytical(2) - p_analytical(1)) / h
  elseif (I == NX) then
    dpdx = (p_analytical(NX) - p_analytical(NX-1)) / h
  else
    dpdx = (p_analytical(I+1) - p_analytical(I-1)) / (2.0*h)
  end if
  u_an = -(k/mu) * dpdx
  write(IO, '(3ES14.6)') x(I), p_analytical(I), u_an
end do
close(IO)

open(IO, file='final.dat', status='old', position='append')
do I = 1, NX
  if (I == 1) then
    dpdx = (p(2)-p(1))/h
  elseif (I == NX) then
    dpdx = (p(NX)-p(NX-1))/h
  else
    dpdx = (p(I+1)-p(I-1))/(2.0*h)
  end if
  u_num = -(k/mu) * dpdx
  write(IO, '(4ES14.6)') x(I), p(I), u_num, p_analytical(I)
end do
close(IO)

  open(IO, file='Res.dat')
  call Output(NX, x, p_init, p_mid, p_final)
  close(IO)

  open(IO, file='final.dat')
  write(IO, '(A)') '# x            p             u             rho '
  do I = 1, NX

    if (I == 1) then
      F_left = -(k/mu) * (p(2) - p(1)) / h
    else if (I == NX) then
      F_left = -(k/mu) * (p(NX) - p(NX-1)) / h
    else
      F_left = -(k/mu) * (p(I+1) - p(I-1)) / (2.0*h)
    end if
    write(IO, '(4ES14.6)') x(I), p(I), F_left, p(I)
  end do
  close(IO)

contains


  function A_func(xx, A0, AL, L, mode) result(A_val)
    real(8), intent(in) :: xx, A0, AL, L
    integer, intent(in) :: mode
    real(8) :: A_val
    select case(mode)
    case(1)
      A_val = A0
    case(2)
      A_val = A0 + (AL - A0) * xx / L
    case(3)
      A_val = A0 + (AL - A0) * (xx/L)**2
    case default
      A_val = A0
    end select
  end function A_func
function IntegrateInvA(xx, x_vals, A_vals, N, L_full) result(res)
  implicit none
  real(8), intent(in) :: L_full
  integer, intent(in) :: N
  real(8), intent(in) :: x_vals(N), A_vals(N)
  real(8) :: xx, res
  integer :: i
  real(8) :: x1, x2, A1, A2, sum_int

  if (xx <= x_vals(1)) then
    res = 0.0
    return
  end if
  if (xx >= x_vals(N)) then
    xx = x_vals(N)
  end if

  sum_int = 0.0
  do i = 1, N-1
    if (x_vals(i+1) < xx) then
      x1 = x_vals(i)
      x2 = x_vals(i+1)
      A1 = A_vals(i)
      A2 = A_vals(i+1)
      sum_int = sum_int + 0.5*(x2-x1)*(1.0/A1 + 1.0/A2)
    else
      x1 = x_vals(i)
      x2 = xx
      A1 = A_vals(i)

      A2 = A_vals(i) + (A_vals(i+1)-A_vals(i))/(x_vals(i+1)-x_vals(i))*(xx-x_vals(i))
      sum_int = sum_int + 0.5*(x2-x1)*(1.0/A1 + 1.0/A2)
      exit
    end if
  end do
  res = sum_int
end function IntegrateInvA
end program GasFiltration

subroutine Output(NX, X, U_init, U_mid, U_final)
  implicit none
  integer, intent(in) :: NX
  real(8), intent(in) :: X(NX), U_init(NX), U_mid(NX), U_final(NX)
  integer :: i

  write(12, '(A)') '#   x       p_initial      p_mid          p_final'

  do i = 1, NX
    write(12, '(4ES14.6)') X(i), U_init(i), U_mid(i), U_final(i)
  end do

end subroutine Output
