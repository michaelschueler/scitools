module scitools_gauss_legendre_rule
!! Fixed n-point Gauss-Legendre quadrature rules on an interval [a, b], for any n.
!!
!! The nodes $x_k = \cos\theta_k$ are the roots of the Legendre polynomial $P_n$. Newton's
!! iteration runs in $\theta$, from the Tricomi guess $\theta_k \approx \pi (k - 1/4)/(n + 1/2)$,
!! using the symmetry $x_{n+1-k} = -x_k$; $P_n$ and $P_{n-1}$ come from the three-term
!! recurrence. The weights $w_k = 2\sin^2\theta_k / (n (P_{n-1} - x_k P_n))^2$ use
!! $1 - x_k^2 = \sin^2\theta_k$. Near the ends the recurrence is evaluated in
!! $u = 1 - x = 2\sin^2(\theta/2)$ (exact in $\theta$): evaluating it at the rounded node
!! $x = \cos\theta$ would cost $\sim n^2\epsilon$ in the outer weights.
!! Accuracy (tested against 34-digit references up to n = 64,
!! `test/test_gauss_legendre_rule.F90`): nodes to about 1 ulp, weights to about
!! $n\epsilon$ relative (rounding in the recurrence), e.g. 3e-14 at n = 64.
!!
!! Rules are returned in ascending order, scaled from [-1, 1] to [a, b].
!======================================================================================
   use scitools_def,only: dp
   use scitools_utils,only: stop_error
   implicit none
   private
   public :: gauss_legendre_rule

contains
!--------------------------------------------------------------------------------------
   subroutine gauss_legendre_rule(n, x, w, a, b)
   !! n-point Gauss-Legendre rule on [a, b] (default [-1, 1]).
      integer,intent(in)           :: n    !! number of points (n >= 1)
      real(dp),intent(out)         :: x(:) !! nodes, ascending, dimension n
      real(dp),intent(out)         :: w(:) !! weights, dimension n
      real(dp),intent(in),optional :: a    !! lower bound of the interval (default -1)
      real(dp),intent(in),optional :: b    !! upper bound of the interval (default 1)
      real(dp),parameter :: pi = acos(-1.0_dp)
      integer,parameter  :: maxit = 100
      real(dp) :: th, dth, t, u, st, pn, pm, lb, ub, half
      integer :: k, it, nconv

      if (n < 1) call stop_error("gauss_legendre_rule: n must be positive")
      if (size(x) < n .or. size(w) < n) call stop_error("gauss_legendre_rule: arrays too small")

      do k = 1, (n + 1) / 2
         th = pi * (k - 0.25_dp) / (n + 0.5_dp)
         nconv = 0
         do it = 1, maxit
            t = cos(th)
            u = 2.0_dp * sin(0.5_dp * th)**2
            st = sin(th)
            call legendre_pn(n, t, u, pn, pm)
            ! d P_n(cos th) / d th = -sin th P_n'(t) = n (t P_n - P_{n-1}) / sin th
            dth = pn * st / (n * (t * pn - pm))
            th = th - dth
            ! relative test (theta is small near the ends), then one more step
            if (abs(dth) <= epsilon(1.0_dp) * th) nconv = nconv + 1
            if (nconv == 2) exit
         end do
         t = cos(th)
         u = 2.0_dp * sin(0.5_dp * th)**2
         st = sin(th)
         call legendre_pn(n, t, u, pn, pm)
         ! th_k increases with k: x(n+1-k) = cos(th_k) > 0
         x(n + 1 - k) = t
         x(k) = -t
         w(k) = 2.0_dp * st**2 / (n * (pm - pn + u * pn))**2
         w(n + 1 - k) = w(k)
      end do
      if (mod(n, 2) == 1) x((n + 1) / 2) = 0.0_dp

      lb = -1.0_dp
      ub = 1.0_dp
      if (present(a)) lb = a
      if (present(b)) ub = b
      if (present(a) .or. present(b)) then
         half = 0.5_dp * (ub - lb)
         x(1:n) = 0.5_dp * (ub + lb) + half * x(1:n)
         w(1:n) = half * w(1:n)
      end if

   end subroutine gauss_legendre_rule
!--------------------------------------------------------------------------------------
   pure subroutine legendre_pn(n, t, u, pn, pm)
   !! $P_n(t)$ and $P_{n-1}(t)$ by the three-term recurrence (n >= 1); for t > 1/2 the products
   !! t p are formed as p - u p with u = 1 - t given exactly.
      integer,intent(in)   :: n
      real(dp),intent(in)  :: t
      real(dp),intent(in)  :: u  !! 1 - t, accurate to full relative precision
      real(dp),intent(out) :: pn !! P_n(t)
      real(dp),intent(out) :: pm !! P_{n-1}(t)
      real(dp) :: p2
      integer :: k

      pm = 1.0_dp
      if (t > 0.5_dp) then
         pn = 1.0_dp - u
         do k = 2, n
            ! (2k-1) t p - (k-1) q = (k-1)(p - q) + k p - (2k-1) u p
            p2 = ((k - 1) * (pn - pm) + k * pn - (2*k - 1) * u * pn) / k
            pm = pn
            pn = p2
         end do
      else
         pn = t
         do k = 2, n
            p2 = ((2*k - 1) * t * pn - (k - 1) * pm) / k
            pm = pn
            pn = p2
         end do
      end if

   end subroutine legendre_pn
!--------------------------------------------------------------------------------------
end module scitools_gauss_legendre_rule
