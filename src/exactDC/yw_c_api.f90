! Stable C calling convention for the existing exact-DC kernels.
module exact_dc_c_api
  use iso_c_binding, only: c_double, c_int
  implicit none
contains

  subroutine c_exchangelda(n, rs_1, lambda, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rs_1(n)
    real(c_double), value :: lambda
    real(c_double), intent(out) :: ex(n), vx(n)
    call exchangelda(ex, vx, rs_1, lambda, int(n))
  end subroutine

  subroutine c_fexchange(n, xs, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: xs(n)
    real(c_double), intent(out) :: ex(n), vx(n)
    call fexchange(xs, ex, vx, int(n))
  end subroutine

  subroutine c_corrlda(n, rsi, lambda, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rsi(n)
    real(c_double), value :: lambda
    real(c_double), intent(out) :: ex(n), vx(n)
    call corrlda(ex, vx, rsi, lambda, int(n))
  end subroutine

  subroutine c_corrlda_2(n, rs, lambda, eps, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rs(n)
    real(c_double), value :: lambda, eps
    real(c_double), intent(out) :: ex(n), vx(n)
    call corrlda_2(ex, vx, rs, lambda, eps, int(n))
  end subroutine

  subroutine c_ecvc_reduce(n, rsi, lambda, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rsi(n)
    real(c_double), value :: lambda
    real(c_double), intent(out) :: ex(n), vx(n)
    call ecvc_reduce(rsi, lambda, ex, vx, int(n))
  end subroutine

  subroutine c_ecvc_reduce_di_2(n, rs, eps, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rs(n)
    real(c_double), value :: eps
    real(c_double), intent(out) :: ex(n), vx(n)
    call ecvc_reduce_di_2(rs, eps, ex, vx, int(n))
  end subroutine

  subroutine c_ecvc_reduce_yw_2(n, rs, lambda, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rs(n)
    real(c_double), value :: lambda
    real(c_double), intent(out) :: ex(n), vx(n)
    call ecvc_reduce_yw_2(rs, lambda, ex, vx, int(n))
  end subroutine

  subroutine c_ecvc_reduce_yw_2_bad(n, rs, lambda, ex, vx) bind(C)
    integer(c_int), value :: n
    real(c_double), intent(in) :: rs(n)
    real(c_double), value :: lambda
    real(c_double), intent(out) :: ex(n), vx(n)
    call ecvc_reduce_yw_2_bad(rs, lambda, ex, vx, int(n))
  end subroutine

  function c_f1(coef, x, x2, x4, x6) result(v) bind(C)
    real(c_double), intent(in) :: coef(5)
    real(c_double), value :: x, x2, x4, x6
    real(c_double) :: v
    real(c_double), external :: f1
    v = f1(coef, x, x2, x4, x6)
  end function

  function c_f2(coef, x2, x3, x4) result(v) bind(C)
    real(c_double), intent(in) :: coef(4)
    real(c_double), value :: x2, x3, x4
    real(c_double) :: v
    real(c_double), external :: f2
    v = f2(coef, x2, x3, x4)
  end function

  function c_f3(coef, x2, x3, x4) result(v) bind(C)
    real(c_double), intent(in) :: coef(3)
    real(c_double), value :: x2, x3, x4
    real(c_double) :: v
    real(c_double), external :: f3
    v = f3(coef, x2, x3, x4)
  end function

  function c_f4(coef, x2, x4) result(v) bind(C)
    real(c_double), intent(in) :: coef(2)
    real(c_double), value :: x2, x4
    real(c_double) :: v
    real(c_double), external :: f4
    v = f4(coef, x2, x4)
  end function

  subroutine c_corlda(rs, ec, vc) bind(C)
    real(c_double), value :: rs
    real(c_double), intent(out) :: ec, vc
    call corlda(ec, vc, rs)
  end subroutine

  subroutine c_gcor(rs, a, a1, b1, b2, b3, b4, p, gg, ggrs) bind(C)
    real(c_double), value :: rs, a, a1, b1, b2, b3, b4
    integer(c_int), value :: p
    real(c_double), intent(out) :: gg, ggrs
    call gcor(gg, ggrs, rs, a, a1, b1, b2, b3, b4, int(p))
  end subroutine
end module
