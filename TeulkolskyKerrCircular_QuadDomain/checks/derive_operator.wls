(* Independent derivation of the even/odd hyperboloidal Teukolsky m-mode operator (Ref. 7, Secs. II-IV)
   from the BL Teukolsky operator, Eq. (18). Units rh = lambda = 1, radial fixing (rho_o = 0).
   Compares with the coefficients coded in src/hyperboloidal_functions.c (copied by hand into codeE/codeO below;
   update them if Diff_Operator changes). "code - derived" must print zero vectors.
   Run: wolframscript -file checks/derive_operator.wls *)
rh = 1; lam = 1; M = (1 + k^2)/2; a = k rh;
Delta = r^2 - 2 M r + a^2;
sig = rh/r;
H[x_] := -1/x + (1 + k^2) Log[x] + (1 + k^2)/(1 - k^2) Log[1 - x] - k^2 (1 + k^2)/(1 - k^2) Log[1 - k^2 x];
phis[x_] := k/(1 - k^2) Log[1 - x] - k/(1 - k^2) Log[1 - k^2 x];
Om = sig/lam; Dbar = Om^2 Delta;
pref = lam^ss Om^(1 + 2 ss) Dbar^(-ss) Exp[sf H[sig] + I m phis[sig]];
F = pref Phi[sig, x];
dt = sf/lam; dp = I m;
OpBL = -((r^2 + a^2)^2/Delta - a^2 (1 - x^2)) dt^2 F - (4 M a r/Delta) dt dp F - (a^2/Delta - 1/(1 - x^2)) dp^2 F +
   Delta D[F, {r, 2}] + 2 (1 + ss) (r - M) D[F, r] + (1 - x^2) D[F, {x, 2}] - 2 x D[F, x] +
   2 ss (M (r^2 - a^2)/Delta - r - I a x) dt F + 2 ss (a (r - M)/Delta + I x/(1 - x^2)) dp F - ss (ss x^2/(1 - x^2) - 1) F;
Dop = Simplify[(OpBL/pref) /. r -> rh/s1, Assumptions -> 0 < s1 < 1 && -1 < k < 1];
(* Dop acts on Phi[s1, x]: normalisation check, coefficient of Phi^(2,0) *)
cSS = Simplify[Coefficient[Dop /. Derivative[2, 0][Phi][__] -> QQ, QQ]];
Print["c_sigmasigma = ", Factor[cSS]];
(* regularisation, even/odd split, y = x^2 *)
d1 = Abs[m - ss]; d2 = Abs[m + ss];
reg[expr_] := expr /. {Phi -> Function[{u, v}, psi[u, v] (1 + v)^(-d1/2) (1 - v)^(-d2/2)]};
DN = Simplify[(1 + x)^(d1/2) (1 - x)^(d2/2) reg[Dop], Assumptions -> -1 < x < 1];
DN = DN /. psi -> Function[{u, v}, PE[u, v^2] + v PO[u, v^2]];
DS = DN /. x -> -x;
EqE = Simplify[((DN + DS)/2) /. x -> Sqrt[y], Assumptions -> 0 < y < 1];
EqO = Simplify[((DN - DS)/(2 x)) /. x -> Sqrt[y], Assumptions -> 0 < y < 1];
rules = {Derivative[2, 0][PE][__] -> eSS, Derivative[1, 0][PE][__] -> eS, Derivative[0, 2][PE][__] -> eYY, Derivative[0, 1][PE][__] -> eY, Derivative[1, 1][PE][__] -> eSY, PE[__] -> e0,
         Derivative[2, 0][PO][__] -> oSS, Derivative[1, 0][PO][__] -> oS, Derivative[0, 2][PO][__] -> oYY, Derivative[0, 1][PO][__] -> oY, Derivative[1, 1][PO][__] -> oSY, PO[__] -> o0};
vars = {eSS, eS, eYY, eY, eSY, e0, oSS, oS, oYY, oY, oSY, o0};
cE = Coefficient[Expand[EqE /. rules], #] & /@ vars;
cO = Coefficient[Expand[EqO /. rules], #] & /@ vars;
Print["E eq: residual after linear part: ", Simplify[Expand[EqE /. rules] - cE.vars]];
(* coded coefficients (hyperboloidal_functions.c, after the *=-1), rh=lambda=1 *)
codeE = {
  -(-((-1 + s1) s1^2 (-1 + k^2 s1))),
  -((2 sf (-1 + (2 + k^2 (3 - 2 s1) - 2 k^4 (-1 + s1)) s1^2)) + s1 (-2 (1 + ss) + s1 (3 + 2 I m k + ss + k^2 (3 - 4 s1 + ss)))),
  -(4 y (y - 1)),
  -(-2 (1 + y (-3 + d1 + d2))),
  0,
  -((sf^2 (4 (1 + s1) + k^2 (7 + y + 4 k^2 + 4 (2 + 2 k^2 + k^4) s1 - 4 (1 + k^2)^2 s1^2))) + (2 sf ((2 + k^4 (2 - 3 s1) - 3 k^2 (-1 + s1)) s1 + I m (k + 2 k (1 + k^2) s1) + (1 + k^2) (-1 + s1 + k^2 s1) ss)) + (m^2 + d1 (-1 + d2) - d2 + 4 I m k s1 - 4 k^2 s1^2 + 2 (1 + k^2) s1 (1 + ss) - ss (2 + ss))/2),
  0, 0, 0,
  -(2 y (d1 - d2)),
  0,
  -(d1 - d2 + 2 I sf y ss k)};
codeO = {
  0, 0, 0,
  -(2 (d1 - d2)),
  0,
  -(2 I sf k ss),
  -((1 - s1) s1^2 (-1 + k^2 s1)),
  -((2 sf (-1 + (2 + k^2 (3 - 2 s1) - 2 k^4 (-1 + s1)) s1^2)) + s1 (-2 (1 + ss) + s1 (3 + 2 I m k + ss + k^2 (3 - 4 s1 + ss)))),
  -(4 y (y - 1)),
  -(-2 (3 + y (-5 + d1 + d2))),
  0,
  -((2 sf ((2 + k^4 (2 - 3 s1) - 3 k^2 (-1 + s1)) s1 + I m (k + 2 k (1 + k^2) s1) + (1 + k^2) (-1 + s1 + k^2 s1) ss)) + (4 + d1 (-3 + d2) - 3 d2 + m^2 + 4 I k m s1 - 4 k^2 s1^2 + 2 (1 + k^2) s1 (1 + ss) - ss (2 + ss))/2 + (sf^2 (4 (1 + s1) + k^2 (7 + 4 k^2 + 4 (2 + k^4 + 2 k^2) s1 - 4 (1 + k^2)^2 s1^2 + y))))};
test[kk_, mm_, sss_, Om0_, s1v_, yv_] := Module[{sub, dE, dO, cEn, cOn},
  (* sf = -i m lambda Omega, with lambda = rh; Om0 given in units of 1/M, M = (1+k^2)/2 in rh units -> Omega rh = Om0/M *)
  sub = {k -> kk, m -> mm, ss -> sss, sf -> -I mm Om0/((1 + kk^2)/2) , s1 -> s1v, y -> yv};
  cEn = N[cE /. sub, 20]; cOn = N[cO /. sub, 20];
  dE = N[codeE /. sub, 20]; dO = N[codeO /. sub, 20];
  Print["k=", kk, " m=", mm, " s=", sss, " sigma=", s1v, " y=", yv];
  Print["  derived E: ", NumberForm[Chop[cEn, 10^-14], 6]];
  Print["  code - derived (E): ", Chop[dE - cEn, 10^-12]];
  Print["  code - derived (O): ", Chop[dO - cOn, 10^-12]];
];
test[3/10, 2, -2, 1/(10^(3/2) + 0.6), 0.37, 0.41];
test[-6/10, 3, -2, 1/(10^(3/2) - 0.6), 0.71, 0.23];
test[3/10, 1, 0, 0.031, 0.55, 0.8];
test[9/10, -2, -2, 0.05, 0.2, 0.9];
