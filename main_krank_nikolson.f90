program GasFiltration_CN
  implicit none
  integer, parameter :: IO = 12, MON = 13
  integer :: NX, NT, I, J, ISCHEME, N_mid
  integer :: iMon1, iMon2, iMon3
  real(8), allocatable :: p(:), p_new(:), x(:)
  real(8), allocatable :: p_init(:), p_mid(:), p_final(:)
  real(8), allocatable :: A_nodes(:), A_half(:)
  real(8), allocatable :: u_mon(:)
  real(8), allocatable :: a(:), b(:), c(:), d(:)
  real(8) :: L, h, VNM, dt, t, Time
  real(8) :: p0, pL, k, mu, A0, AL
  real(8) :: theta, D_max
  real(8) :: x1, x2, x3
  real(8) :: u1, u2, u3
real(8), allocatable :: p_analytical(:)
real(8) :: Q_const, integral_total, integral_val
real(8) :: dpdx, u_an, u_num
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
  allocate(a(1:NX), b(1:NX), c(1:NX), d(1:NX))
allocate(p_analytical(NX))
  h = L / (NX - 1)
  theta = 0.5d0

  D_max = (k / mu) * max(p0, pL)
  dt = VNM * h**2 / D_max
  NT = nint(Time / dt)
  if (NT == 0) NT = 1
  dt = Time / NT

  write(*,*) 'L =', L, '  h =', h, '  NX =', NX
  write(*,*) 'VNM =', VNM, '  dt =', dt, '  NT =', NT, '  Time =', Time

  x(1) = 0.0d0
  do I = 2, NX
    x(I) = x(I-1) + h
  end do

  do I = 1, NX
    A_nodes(I) = A_func(x(I), A0, AL, L, ISCHEME)
  end do
  do I = 1, NX-1
    A_half(I) = A_func(0.5d0*(x(I)+x(I+1)), A0, AL, L, ISCHEME)
  end do

  p(:) = p0
  p(1) = p0
  p(NX) = pL
  p_init(:) = p(:)

  iMon1 = max(2, min(NX-1, nint(L/4.0d0/h)+1))
  iMon2 = max(2, min(NX-1, nint(L/2.0d0/h)+1))
  iMon3 = max(2, min(NX-1, nint(3.0d0*L/4.0d0/h)+1))

  N_mid = NT / 2
  if (N_mid == 0) N_mid = 1

  open(MON, file='monitor_CN.dat')
  write(MON, '(A)') '# time p1 u1 p2 u2 p3 u3'

  t = 0.0d0
  do I = 1, NT

    call Build_CN_Matrix(p, A_nodes, A_half, k, mu, h, theta, dt, NX, a, b, c, d)

    call Build_RHS(p, A_nodes, A_half, k, mu, h, theta, dt, NX, d)

    call Thomas_Algorithm(a, b, c, d, p_new, NX)

    p_new(1) = p0
    p_new(NX) = pL

    p = p_new
    t = t + dt

    u_mon(1) = -(k/mu) * (p(iMon1+1) - p(iMon1-1)) / (2.0d0*h)
    u_mon(2) = -(k/mu) * (p(iMon2+1) - p(iMon2-1)) / (2.0d0*h)
    u_mon(3) = -(k/mu) * (p(iMon3+1) - p(iMon3-1)) / (2.0d0*h)

    write(MON, '(7ES14.6)') t, p(iMon1), u_mon(1), p(iMon2), u_mon(2), p(iMon3), u_mon(3)

    if (I == N_mid) p_mid(:) = p(:)
  end do

  close(MON)
  p_final(:) = p(:)

integral_total = IntegrateInvA(L, x, A_nodes, NX)

Q_const = (pL**2 - p0**2) / (2.0d0 * integral_total)

do I = 1, NX
  integral_val = IntegrateInvA(x(I), x, A_nodes, NX)
  p_analytical(I) = dsqrt(p0**2 + 2.0d0 * Q_const * integral_val)
end do

open(IO, file='analytical_CN.dat')
write(IO, '(A)') '# x            p_analytical      u_analytical'
do I = 1, NX
  if (I == 1) then
    dpdx = (p_analytical(2) - p_analytical(1)) / h
  else if (I == NX) then
    dpdx = (p_analytical(NX) - p_analytical(NX-1)) / h
  else
    dpdx = (p_analytical(I+1) - p_analytical(I-1)) / (2.0d0*h)
  end if
  u_an = -(k/mu) * dpdx
  write(IO, '(3ES14.6)') x(I), p_analytical(I), u_an
end do
close(IO)

open(IO, file='final_CN.dat', status='old', position='append')
write(IO, '(A)') '# ---- analytical solution added: p_analytical ----'
do I = 1, NX
  if (I == 1) then
    dpdx = (p(2)-p(1))/h
  else if (I == NX) then
    dpdx = (p(NX)-p(NX-1))/h
  else
    dpdx = (p(I+1)-p(I-1))/(2.0d0*h)
  end if
  u_num = -(k/mu) * dpdx
  write(IO, '(4ES14.6)') x(I), p(I), u_num, p_analytical(I)
end do
close(IO)
  open(IO, file='Res_CN.dat')
  call Output(NX, x, p_init, p_mid, p_final)
  close(IO)

  open(IO, file='final_CN.dat')
  write(IO, '(A)') '# x p u rho'
  do I = 1, NX
    if (I == 1) then
      u1 = -(k/mu) * (p(2) - p(1)) / h
    else if (I == NX) then
      u1 = -(k/mu) * (p(NX) - p(NX-1)) / h
    else
      u1 = -(k/mu) * (p(I+1) - p(I-1)) / (2.0d0*h)
    end if
    write(IO, '(4ES14.6)') x(I), p(I), u1, p(I)
  end do
  close(IO)

contains

  function A_func(xx, A0, AL, L, mode) result(A_val)
    real(8), intent(in) :: xx, A0, AL, L
    integer, intent(in) :: mode
    real(8) :: A_val
    select case(mode)
    case(1); A_val = A0
    case(2); A_val = A0 + (AL - A0) * xx / L
    case(3); A_val = A0 + (AL - A0) * (xx/L)**2
    case default; A_val = A0
    end select
  end function A_func
function IntegrateInvA(xx, x_vals, A_vals, N) result(res)
  implicit none
  real(8), intent(in) :: xx
  integer, intent(in) :: N
  real(8), intent(in) :: x_vals(N), A_vals(N)
  real(8) :: res
  integer :: i
  real(8) :: x1, x2, A1, A2

  if (xx <= x_vals(1)) then
    res = 0.0d0
    return
  end if

  res = 0.0d0
  do i = 1, N-1
    if (xx >= x_vals(i+1)) then
      x1 = x_vals(i); x2 = x_vals(i+1)
      A1 = A_vals(i); A2 = A_vals(i+1)
      res = res + 0.5d0*(x2-x1)*(1.0d0/A1 + 1.0d0/A2)
    else
      x1 = x_vals(i); x2 = xx
      A1 = A_vals(i)
      A2 = A_vals(i) + (A_vals(i+1)-A_vals(i))/(x_vals(i+1)-x_vals(i))*(xx-x_vals(i))
      res = res + 0.5d0*(x2-x1)*(1.0d0/A1 + 1.0d0/A2)
      exit
    end if
  end do
end function IntegrateInvA
  subroutine Build_CN_Matrix(p, A_nodes, A_half, k, mu, h, theta, dt, NX, a, b, c, d)
    integer, intent(in) :: NX
    real(8), intent(in) :: p(:), A_nodes(:), A_half(:), k, mu, h, theta, dt
    real(8), intent(out) :: a(:), b(:), c(:), d(:)
    integer :: j
    real(8) :: alpha_left, alpha_right, coef

    do j = 2, NX-1
      alpha_left  = A_half(j-1) * (k/mu) * 0.5d0*(p(j-1) + p(j)) / h
      alpha_right = A_half(j)   * (k/mu) * 0.5d0*(p(j)   + p(j+1)) / h

      coef = theta * dt / A_nodes(j)

      a(j) = -coef * alpha_left
      c(j) = -coef * alpha_right
      b(j) = 1.0d0 + coef * (alpha_left + alpha_right)
      d(j) = 0.0d0
    end do

    b(1) = 1.0d0;  a(1) = 0.0d0; c(1) = 0.0d0; d(1) = p(1)
    b(NX)= 1.0d0;  a(NX)= 0.0d0; c(NX)= 0.0d0; d(NX)= p(NX)
  end subroutine Build_CN_Matrix

  subroutine Build_RHS(p, A_nodes, A_half, k, mu, h, theta, dt, NX, d)
    integer, intent(in) :: NX
    real(8), intent(in) :: p(:), A_nodes(:), A_half(:), k, mu, h, theta, dt
    real(8), intent(inout) :: d(:)
    integer :: j
    real(8) :: F_left, F_right, rhs, coef

    do j = 2, NX-1
      F_left  = A_half(j-1) * (k/mu) * 0.5d0*(p(j-1)+p(j))   * (p(j)-p(j-1))   / h
      F_right = A_half(j)   * (k/mu) * 0.5d0*(p(j)+p(j+1))   * (p(j+1)-p(j))   / h
      rhs = (F_right - F_left) / (A_nodes(j) * h)

      coef = (1.0d0 - theta) * dt
      d(j) = p(j) + coef * rhs
    end do
  end subroutine Build_RHS

  subroutine Thomas_Algorithm(a, b, c, d, x, n)
    integer, intent(in) :: n
    real(8), intent(in) :: a(:), b(:), c(:), d(:)
    real(8), intent(out) :: x(:)
    real(8), allocatable :: beta(:), gamma(:)
    integer :: i
    allocate(beta(1:n), gamma(1:n))

    beta(1) = b(1)
    gamma(1) = d(1) / beta(1)
    do i = 2, n
      beta(i) = b(i) - a(i) * c(i-1) / beta(i-1)
      gamma(i) = (d(i) - a(i) * gamma(i-1)) / beta(i)
    end do

    x(n) = gamma(n)
    do i = n-1, 1, -1
      x(i) = gamma(i) - c(i) * x(i+1) / beta(i)
    end do
    deallocate(beta, gamma)
  end subroutine Thomas_Algorithm

  subroutine Output(NX, X, U_init, U_mid, U_final)
    integer, intent(in) :: NX
    real(8), intent(in) :: X(NX), U_init(NX), U_mid(NX), U_final(NX)
    integer :: i
    write(12, '(A)') '# x p_initial p_mid p_final'
    do i = 1, NX
      write(12, '(4ES14.6)') X(i), U_init(i), U_mid(i), U_final(i)
    end do
  end subroutine Output

end program GasFiltration_CN
