(* ::Package:: *)
(*
  Form-factor models for Chi2LinearFit, plus shared z-map helpers.

  BCLModel[<|
    "nMax"      -> nMax,   (* free coeffs a_0..a_nMax  (N = nMax+1) *)
    "tPlus"     -> tPlus,
    "t0"        -> t0,
    "pole"      -> "none" | "simple" | "blaschke",
    "Mp"        -> Mp,     (* required unless pole = "none" *)
    "dFdz0"     -> False   (* optional; True: s-wave / improved BCL, dF/dz = 0 at z = -1 *)
  |>]

  BCL: F(q2) = P(q2) * Sum_n a_n phi_n(z)

  Basis phi_n(z):
    dFdz0 False:  z^n
    dFdz0 True:   z^n - (-1)^(n-K) (n/K) z^K ,  K = nMax+1
                                 (so dF/dz vanishes at the pair threshold z = -1)

  Pole options P(q2):
    "none"     -> 1
    "simple"   -> 1/(1 - q2/Mp^2)
    "blaschke" -> (1 - z_p z)/(z_p - z),  z_p = z(Mp^2)

  t0 choice: t0Sym[tPlus, q2a, q2b] so that z(q2a) = -z(q2b).
  Common cases: t0Sym[tPlus, 0, tMax], t0Sym[tPlus, 0, Mp^2].
  Pole at z = 0 is just t0 = Mp^2.
*)

BeginPackage["ModelFF`"];

zOf::usage = "zOf[q2, tPlus, t0] conformal map.";
qOfZ::usage = "qOfZ[z, tPlus, t0] inverse of zOf.";
t0Sym::usage = "t0Sym[tPlus, q2a, q2b] chooses t0 so that z(q2a)=-z(q2b).";
BCLModel::usage = "BCLModel[spec] BCL z-expansion model for Chi2LinearFit.";
PoleResidue::usage = "PoleResidue[fit] Res_{q2=Mp^2} F = lim (q2-Mp^2) F [GeV^2].";
HasPole::usage = "HasPole[fit] True if a pole factor is used.";

Begin["`Private`"];

zOf[q2_, tPlus_, t0_] := Module[{sp, s0},
  sp = Sqrt[tPlus - q2];
  s0 = Sqrt[tPlus - t0];
  (sp - s0)/(sp + s0)
];

qOfZ[z_, tPlus_, t0_] :=
  tPlus - (tPlus - t0) ((1 + z)/(1 - z))^2;

(* t0 such that z(q2a) = -z(q2b). *)
t0Sym[tPlus_, q2a_, q2b_] :=
  tPlus - Sqrt[(tPlus - q2a) (tPlus - q2b)];

zPower[z_, n_] := If[n == 0, 1., z^n];

(* Free-coefficient basis. With dFdz0 -> True, K = nMax+1 and
   phi_n(z) = z^n - (-1)^(n-K) (n/K) z^K so dF/dz = 0 at z = -1. *)
bclBasis[z_, n_, nMax_, dFdz0Q_] := Module[{K = nMax + 1},
  If[TrueQ[dFdz0Q],
    zPower[z, n] - (-1)^(n - K) (n/K) zPower[z, K],
    zPower[z, n]
  ]
];

polePrefactor[q2_, Mp_, tPlus_, t0_, "none"] := 1.;
polePrefactor[q2_, Mp_, tPlus_, t0_, "simple"] := 1/(1 - q2/Mp^2);
polePrefactor[q2_, Mp_, tPlus_, t0_, "blaschke"] := Module[
  {z = zOf[q2, tPlus, t0], zp = zOf[Mp^2, tPlus, t0]},
  (1 - zp z)/(zp - z)
];

blaschkeUnitlessJac[Mp_, tPlus_] := 4. (tPlus - Mp^2)/Mp^2;

BCLModel::badpole = "Unknown pole option `1`. Use none, simple, or blaschke.";
BCLModel::badnmax = "nMax must be a non-negative integer (got `1`).";

normalizePole[spec_] := Module[{p = Lookup[spec, "pole", "none"]},
  If[! MemberQ[{"none", "simple", "blaschke"}, p],
    Message[BCLModel::badpole, p];
    Return[$Failed]
  ];
  p
];

HasPole[obj_Association] :=
  Lookup[obj, "pole", "none"] =!= "none" &&
    NumericQ[Lookup[obj, "Mp", Null]];

BCLModel[spec_Association] := Module[
  {nMax = spec["nMax"],
   tPlus = spec["tPlus"],
   t0 = spec["t0"],
   pole = normalizePole[spec],
   Mp = Lookup[spec, "Mp", Null],
   dFdz0Q = TrueQ @ Lookup[spec, "dFdz0", False],
   basis},

  (* validate inputs *)
  If[! (IntegerQ[nMax] && nMax >= 0),
    Message[BCLModel::badnmax, nMax];
    Return[$Failed]
  ];
  If[pole === $Failed, Return[$Failed]];
  If[pole =!= "none" && ! NumericQ[Mp], Return[$Failed]];

  (* design basis: F(q2) = P(q2) Sum_n a_n phi_n(z) *)
  basis = Function[{q2},
    Module[{z, P},
      z = zOf[q2, tPlus, t0];
      P = polePrefactor[q2, Mp, tPlus, t0, pole];
      Table[P bclBasis[z, n, nMax, dFdz0Q], {n, 0, nMax}]
    ]
  ];
  <|
    "basis" -> basis,
    "nParams" -> nMax + 1,
    "nMax" -> nMax,
    "tPlus" -> tPlus,
    "t0" -> t0,
    "pole" -> pole,
    "Mp" -> Mp,
    "dFdz0" -> dFdz0Q
  |>
];

PoleResidue[fit_Association] := Module[
  {Mp = fit["Mp"], tPlus = fit["tPlus"], t0 = fit["t0"],
   nMax = fit["nMax"], pole = fit["pole"],
   dFdz0Q = TrueQ @ Lookup[fit, "dFdz0", False],
   z, phi, r0, dr0, jac, var},

  (* validate inputs *)
  If[! HasPole[fit], Return[$Failed]];
  z = zOf[Mp^2, tPlus, t0];
  If[! (NumericQ[z] && Chop[Im[z]] == 0), Return[$Failed]];
  z = Re[z];

  (* Res_{q2=Mp^2} F = lim (q2-Mp^2) F = Mp^2 jac r0, r0 = Sum a_n phi_n(z_p).
     jac = -1 (simple pole 1/(1-q2/Mp^2)) or Blaschke dq2 Jacobian. *)
  phi = Table[bclBasis[z, n, nMax, dFdz0Q], {n, 0, nMax}];
  If[! VectorQ[phi, NumericQ], Return[$Failed]];

  r0 = fit["a"].phi;
  var = phi.fit["covA"].phi;
  If[! (NumericQ[var] && Chop[Im[var]] == 0 && Re[var] >= 0),
    Return[$Failed]
  ];
  dr0 = Sqrt[Re[var]];
  jac = Switch[pole,
    "simple", -1.,
    "blaschke", blaschkeUnitlessJac[Mp, tPlus],
    _, Return[$Failed]
  ];
  If[! (NumericQ[r0] && Chop[Im[r0]] == 0 && NumericQ[jac] && Chop[Im[jac]] == 0),
    Return[$Failed]
  ];
  r0 = Re[r0]; jac = Re[jac];

  <|
    "residue" -> Mp^2 jac r0,
    "error" -> Abs[Mp^2 jac] dr0,
    "zPole" -> z,
    "Mp" -> Mp
  |>
];

End[];
EndPackage[];
