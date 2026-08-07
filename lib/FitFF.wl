(* ::Package:: *)
(*
  Fitting methods for form-factor analyses.

  Chi2LinearFit: y = X.a with known covariance Sigma.
  The model is arbitrary so long as it is linear in its parameters:

    model["basis"][q2]  ->  design row  {phi_0(q2), ..., phi_{n-1}(q2)}
    model["nParams"]    ->  n

  Extra keys on `model` (kinematics, labels, ...) are copied into the fit
  result for convenience.
*)

BeginPackage["FitFF`"];

Chi2LinearFit::usage = "Chi2LinearFit[y, cov, q2s, model] linear correlated chi^2 fit.";
Chi2Value::usage = "Chi2Value[q2, fit] model value at q2.";
Chi2Error::usage = "Chi2Error[q2, fit] 1-sigma uncertainty at q2.";
Chi2DesignMatrix::usage = "Chi2DesignMatrix[q2s, model] design matrix X.";

Begin["`Private`"];

Chi2DesignMatrix[q2s_List, model_Association] :=
  model["basis"] /@ q2s;

Chi2LinearFit[y_List, cov_?MatrixQ, q2s_List, model_Association] := Module[
  {n = Length[y], nPar = model["nParams"],
   covR, W, X, xtw, covA, a, resid, chi2, dof, meta},

  (* validate inputs *)
  If[Length[q2s] =!= n, Return[$Failed]];
  If[Dimensions[cov] =!= {n, n}, Return[$Failed]];
  If[! (MatrixQ[cov, NumericQ] &&
      AllTrue[Flatten[Chop[Im[cov]]], # == 0 &]),
    Return[$Failed]
  ];
  covR = Re[cov];

  W = Check[Inverse[covR], $Failed];
  If[W === $Failed, Return[$Failed]];

  X = Chi2DesignMatrix[q2s, model];
  If[Dimensions[X] =!= {n, nPar}, Return[$Failed]];

  (* weighted least squares:
       covA = (X^T W X)^{-1},  a = covA X^T W y,  chi2 = r^T W r *)
  xtw = Transpose[X].W;
  covA = Check[Inverse[xtw.X], $Failed];
  If[covA === $Failed, Return[$Failed]];
  If[! (MatrixQ[covA, NumericQ] &&
      AllTrue[Flatten[Chop[Im[covA]]], # == 0 &]),
    Return[$Failed]
  ];
  covA = Re[covA];

  a = covA.xtw.y;
  If[! VectorQ[a, NumericQ], Return[$Failed]];

  resid = y - X.a;
  chi2 = resid.W.resid;
  If[! (NumericQ[chi2] && Chop[Im[chi2]] == 0 && Re[chi2] >= 0),
    Return[$Failed]
  ];
  chi2 = Re[chi2];

  dof = n - nPar;
  meta = KeyDrop[model, {"basis"}];
  Join[
    meta,
    <|
      "a" -> a,
      "covA" -> covA,
      "chi2" -> chi2,
      "dof" -> dof,
      "chi2pdof" -> If[dof > 0, chi2/dof, Null],
      "model" -> model,
      "q2Fit" -> q2s
    |>
  ]
];

Chi2Value[q2_, fit_Association] :=
  fit["a"].fit["model"]["basis"][q2];

Chi2Error[q2_, fit_Association] := Module[{g, var},
  g = fit["model"]["basis"][q2];
  var = g.fit["covA"].g;
  If[! (NumericQ[var] && Chop[Im[var]] == 0 && Re[var] >= 0),
    Return[$Failed]
  ];
  Sqrt[Re[var]]
];

End[];
EndPackage[];
