(* ::Package:: *)

(*
  BCL z-expansion fits of lattice radiative form factors FA and FV for Ds and D+.
  Prefactors for subthreshold poles and the z = -1 slope constraint are configurable.
  Outputs a fit summary and PDF figures versus q^2 and z.

  Edit the meson association in the Run section at the end of this file,
  then evaluate or run:

    wolframscript -script scripts/fit_ff.wl
*)

ClearAll["Global`*"];

(* Project root: works for wolframscript and notebook evaluation. *)
repoRoot = Module[{f = "", dir},
  If[StringQ[$InputFileName] && $InputFileName =!= "", f = $InputFileName];
  If[f === "", f = Quiet @ Check[NotebookFileName[], ""]];
  dir = If[StringQ[f] && f =!= "", DirectoryName[f], Directory[]];
  ParentDirectory[dir]];
SetDirectory[repoRoot];

(* Import constants and form factor data. *)
Get[FileNameJoin[{repoRoot, "lib", "FitFF.wl"}]];
Get[FileNameJoin[{repoRoot, "lib", "ModelFF.wl"}]];
mass = Import["inputs/constants.json", "RawJSON"]["mass"];



(* ::Section::Closed:: *)
(* Analysis helpers *)


(* Resolve t0 from the fit config: "opt" | "zero_pole" | "pole" | {qa, qb}. *)
chooseT0[tp_, Mp_, t0_, tMax_] := Switch[t0,
  "opt", t0Sym[tp, 0, tMax], "zero_pole", t0Sym[tp, 0, Mp^2],
  "pole", Mp^2, _List, t0Sym[tp, t0[[1]], t0[[2]]], _, $Failed];

(* Lattice indices to fit: All, or an explicit list of xgamma values. *)
fitIndex[xs_, All] := Range[Length[xs]];
fitIndex[xs_, sel_List] := Flatten[Position[xs, #] & /@ sel];

(* Pull one form factor from the JSON; build the (symmetrized) fit covariance. *)
loadChannel[ff_, id_, name_, idx_] := Module[{b = ff["form_factor"][id][name], v, e, c},
  v = b["values"]; e = b["errors"];
  c = (c = Outer[Times, e, e]*b["correlation"]; (c + Transpose[c])/2);
  <|"values" -> v, "errors" -> e, "valuesFit" -> v[[idx]],
    "errorsFit" -> e[[idx]], "covFit" -> c[[idx, idx]]|>];

(* Correlated chi^2 BCL fit for one channel (FA or FV). *)
fitChannel[chan_, q2_, tp_, Mp_, o_, tMax_] :=
  Join[
    Chi2LinearFit[chan["valuesFit"], chan["covFit"], q2,
      BCLModel[<|"nMax" -> o["nParams"] - 1, "tPlus" -> tp,
        "t0" -> chooseT0[tp, Mp, o["t0"], tMax], "pole" -> o["pole"],
        "Mp" -> Mp, "dFdz0" -> o["dFdz0"]|>]],
    <|"t0Choice" -> o["t0"]|>];



(* ::Section::Closed:: *)
(* Plot style *)


(* FA (warm), FV (cool); grey for lattice points excluded from the fit. *)
colA = RGBColor[0.85, 0.33, 0.10];
colV = RGBColor[0.00, 0.45, 0.70];
colExtra = GrayLevel[0.65];
bandOpacity = 0.22;
markerSize = 0.018;

filledMarker[color_, "circle"] :=
  Graphics[{FaceForm[color], EdgeForm[None], Disk[]}, PlotRange -> 1, ImagePadding -> 0];
filledMarker[color_, "square"] :=
  Graphics[{FaceForm[color], EdgeForm[None], Rectangle[{-1, -1}, {1, 1}]},
    PlotRange -> 1, ImagePadding -> 0];

(* Legend glyph: marker + vertical error bar. *)
legendMarker[color_, shape_] := Graphics[{
  color, AbsoluteThickness[1.2], CapForm["Butt"],
  Line[{{0, -1}, {0, 1}}],
  Line[{{-0.35, -1}, {0.35, -1}}],
  Line[{{-0.35, 1}, {0.35, 1}}],
  FaceForm[color], EdgeForm[None],
  Switch[shape,
    "circle", Disk[{0, 0}, 0.35],
    "square", Rectangle[{-0.32, -0.32}, {0.32, 0.32}]]
}, PlotRange -> {{-1, 1}, {-1.3, 1.3}}, ImageSize -> 18];

bandSwatch[color_] := Graphics[{
  FaceForm[Directive[color, Opacity[Max[bandOpacity, 0.35]]]], EdgeForm[None],
  Rectangle[{0, 0}, {1, 0.55}]
}, ImageSize -> {28, 12}];

legendEntry[label_, glyph_] := Row[{
  glyph, Spacer[6],
  Style[TraditionalForm @ label, FontFamily -> "Times", FontSize -> 14]
}, Alignment -> Center];

(* Lattice points (left) and BCL band swatches (right). *)
ffLegend[fitFA_, fitFV_] := Framed[
  Grid[{
    {legendEntry[Subscript["F", "A"], legendMarker[colA, "circle"]],
     legendEntry[Subscript["BCL", fitFA["nMax"] + 1], bandSwatch[colA]]},
    {legendEntry[-Subscript["F", "V"], legendMarker[colV, "square"]],
     legendEntry[Subscript["BCL", fitFV["nMax"] + 1], bandSwatch[colV]]}
  }, Alignment -> {{Left, Left}, Center}, Spacings -> {1.2, 0.45}],
  FrameStyle -> None, RoundingRadius -> 4];

(* Lattice points as Around[{x, y +/- dy}]; s = -1 flips FV for the usual -FV overlay. *)
aroundPts[xs_, v_, e_, s_: 1] := Transpose[{xs, Around @@@ Transpose[{s v, e}]}];
aroundPtsZ[q2_, v_, e_, fit_, s_: 1] :=
  aroundPts[zOf[#, fit["tPlus"], fit["t0"]] & /@ q2, v, e, s];

(* 1-sigma fit band polygon in (xs, F) space; drops non-real / above-tPlus samples. *)
band[fit_, col_, xs_, qs_, s_, {ylo_, yhi_}] := Module[{y, dy, ok, xk},
  If[Length[xs] < 2, Return[{}]];
  y = s Chi2Value[#, fit] & /@ qs; dy = Chi2Error[#, fit] & /@ qs;
  ok = MapThread[NumericQ[#1] && NumericQ[#2] && Chop[Im[#1]] == 0 &&
    Chop[Im[#2]] == 0 && Re[#3] <= fit["tPlus"] &, {y, dy, qs}];
  If[Count[ok, True] < 2, Return[{}]];
  xk = Pick[xs, ok]; y = Re /@ Pick[y, ok]; dy = Re /@ Pick[dy, ok];
  {FaceForm[Directive[col, Opacity[bandOpacity]]], EdgeForm[None],
    Polygon[Join[Transpose[{xk, Clip[y - dy, {ylo, yhi}]}],
      Reverse @ Transpose[{xk, Clip[y + dy, {ylo, yhi}]}]]]}];

bandQ2[fit_, col_, {a_, b_}, s_, yc_] :=
  With[{g = Subdivide[a, b, 300]}, Graphics[band[fit, col, g, g, s, yc]]];
(* z-band: gap a thin window around the pole so the curve does not cross it. *)
bandZ[fit_, col_, {a_, b_}, s_, yc_] := Module[
  {z0 = Max[a, -1], z1 = Min[b, 1 - 1.*10^-12], zp, g = 2.*10^-3, segs},
  If[z1 <= z0, Return[Graphics[{}]]];
  segs = If[! HasPole[fit], {Subdivide[z0, z1, 300]},
    zp = Re @ zOf[fit["Mp"]^2, fit["tPlus"], fit["t0"]];
    {If[Min[z1, zp - g] > z0, Subdivide[z0, Min[z1, zp - g], 200], {}],
     If[z1 > Max[z0, zp + g], Subdivide[Max[z0, zp + g], z1, 200], {}]}];
  Graphics[Join @@ (band[fit, col, #, qOfZ[#, fit["tPlus"], fit["t0"]] & /@ #, s, yc] & /@ segs)]];

ffFrame[lab_, xr_, yr_] := Sequence[Frame -> True, Axes -> False, AxesOrigin -> {0, 0},
  FrameStyle -> Directive[Black, AbsoluteThickness[1]],
  LabelStyle -> Directive[FontFamily -> "Times", FontSize -> 14],
  ImageSize -> 520, AspectRatio -> 1/GoldenRatio, FrameLabel -> {lab, None},
  PlotRange -> {xr, yr}, PlotRangeClipping -> True, PlotRangePadding -> None];

scatter[fa_, fv_, {cA_, cV_}, leg_: None] := If[fa === {} || fv === {}, Graphics[{}],
  ListPlot[{fa, fv}, PlotStyle -> {cA, cV},
    IntervalMarkersStyle -> AbsoluteThickness[1.2],
    PlotMarkers -> {
      {filledMarker[cA, "circle"], markerSize},
      {filledMarker[cV, "square"], markerSize}},
    Sequence @@ If[leg === None, {}, {PlotLegends -> leg}]]];

(* Fit and excluded points in both q^2 and z; FV entered with s = -1. *)
ptsBundle[q2_, q2All_, fa_, fv_, fA_, fV_, extra_] := Module[{pack},
  pack[qs_, i_, fitFA_, fitFV_] := {
    aroundPts[qs, fa["values"][[i]], fa["errors"][[i]]],
    aroundPts[qs, fv["values"][[i]], fv["errors"][[i]], -1],
    aroundPtsZ[qs, fa["values"][[i]], fa["errors"][[i]], fitFA],
    aroundPtsZ[qs, fv["values"][[i]], fv["errors"][[i]], fitFV, -1]};
  <|"fit" -> {
      aroundPts[q2, fa["valuesFit"], fa["errorsFit"]],
      aroundPts[q2, fv["valuesFit"], fv["errorsFit"], -1],
      aroundPtsZ[q2, fa["valuesFit"], fa["errorsFit"], fA],
      aroundPtsZ[q2, fv["valuesFit"], fv["errorsFit"], fV, -1]},
    "extra" -> If[extra === {}, {{}, {}, {}, {}}, pack[q2All[[extra]], extra, fA, fV]]|>];

(* q^2 and z figures: bands, points, optional pole markers, shared frame. *)
makePlots[fA_, fV_, fa_, fv_, q2_, q2All_, extra_, pQ2_, pZ_] := Module[
  {p = ptsBundle[q2, q2All, fa, fv, fA, fV, extra], xQ, yQ, zR, yZ, leg, poles, qLab},
  {xQ, yQ} = pQ2 /@ {"x", "y"}; {zR, yZ} = pZ /@ {"x", "y"};
  leg[pos_] := Placed[ffLegend[fA, fV], pos];
  qLab = Row[{TraditionalForm @ Superscript[Style["q", Italic], "2"], " [GeV", Superscript["", "2"], "]"}];
  poles = {
    If[HasPole[fA], With[{zp = zOf[fA["Mp"]^2, fA["tPlus"], fA["t0"]]},
      Graphics[{Directive[colA, Dashed], Line[{{zp, yZ[[1]]}, {zp, yZ[[2]]}}]}]], Nothing],
    If[HasPole[fV], With[{zp = zOf[fV["Mp"]^2, fV["tPlus"], fV["t0"]]},
      Graphics[{Directive[colV, Dashed], Line[{{zp, yZ[[1]]}, {zp, yZ[[2]]}}]}]], Nothing]};
  <|"q2" -> Show[bandQ2[fA, colA, xQ, 1, yQ], bandQ2[fV, colV, xQ, -1, yQ],
      scatter[p["extra"][[1]], p["extra"][[2]], {colExtra, colExtra}],
      scatter[p["fit"][[1]], p["fit"][[2]], {colA, colV}, leg[pQ2["legend"]]],
      ffFrame[qLab, xQ, yQ]],
    "z" -> Show[bandZ[fA, colA, zR, 1, yZ], bandZ[fV, colV, zR, -1, yZ],
      scatter[p["extra"][[3]], p["extra"][[4]], {colExtra, colExtra}],
      scatter[p["fit"][[3]], p["fit"][[4]], {colA, colV}, leg[pZ["legend"]]],
      Sequence @@ poles, ffFrame[TraditionalForm @ Style["z", Italic], zR, yZ]]|>];



(* ::Section::Closed:: *)
(* Runners *)


ffLabel["FA"] := Subscript["F", "A"];
ffLabel["FV"] := Subscript["F", "V"];

(* Fit options, then results. *)
reportChannel[name_, fit_] := Module[{lab = ffLabel[name], note, da, corr, p, r},
  note[args___] := Print[Style[Row[{args}], FontSize -> 11]];
  Print[Style[lab, Bold], ":", Style[Row[{" N = ", fit["nMax"] + 1}], FontSize -> 11]];
  note["    pole = ", fit["pole"],
    If[HasPole[fit], Row[{" (Mp = ", fit["Mp"], " GeV)"}], ""]];
  note["    dF/dz(z=-1)=0 constraint = ", fit["dFdz0"]];
  note["    t0 = ", fit["t0Choice"], " (", fit["t0"], " GeV^2)"];
  Print["  -------"];
  da = Sqrt @ Diagonal @ fit["covA"];
  Do[Print["  a", n - 1, " = ", fit["a"][[n]], " +/- ", da[[n]]], {n, Length @ fit["a"]}];
  corr = fit["covA"] / Outer[Times, da, da];
  Print["  corr = ", MatrixForm[corr]];
  p = If[fit["dof"] > 0, SurvivalFunction[ChiSquareDistribution[fit["dof"]], fit["chi2"]], Null];
  Print["  chi^2/dof = ", fit["chi2"], "/", fit["dof"], " = ", fit["chi2pdof"],
    If[NumericQ[p], ",  p = " <> ToString[p], ""]];
  If[! HasPole[fit], Print["  Residue: skipped (pole = none)"],
    r = PoleResidue[fit];
    Print["  Residue = ", r["residue"], " +/- ", r["error"], " GeV^2"]];
];

(* Fit FA/FV, print report, export q^2 and z PDFs. *)
runMeson[id_String, cfg_Association] := Module[
  {fit = cfg["fit"], M = cfg["M"], ff, x, q2All, idx, extra, q2, fa, fv, fA, fV, pl, o2, oz},
  Print[Style["======== " <> id <> " ========", Bold]];
  ff = Import[cfg["dataFile"], "RawJSON"]; x = ff["kinematics"]["values"];
  q2All = M^2 (1 - x); idx = fitIndex[x, fit["fitXgamma"]];
  extra = Complement[Range[Length[x]], idx]; q2 = q2All[[idx]];
  fa = loadChannel[ff, id, "FA", idx]; fv = loadChannel[ff, id, "FV", idx];
  fA = fitChannel[fa, q2, cfg["tPlusA"], cfg["MpA"], fit["FA"], M^2];
  fV = fitChannel[fv, q2, cfg["tPlusV"], cfg["MpV"], fit["FV"], M^2];
  Print[Style["Fits", Bold]];
  reportChannel["FA", fA]; reportChannel["FV", fV];
  pl = makePlots[fA, fV, fa, fv, q2, q2All, extra, cfg["plotQ2"], cfg["plotZ"]];
  o2 = FileNameJoin[{repoRoot, id <> "_form_factors_vs_q2.pdf"}];
  oz = FileNameJoin[{repoRoot, id <> "_form_factors_vs_z.pdf"}];
  Export[o2, pl["q2"]]; Export[oz, pl["z"]];
  Print[Style["Plots", Bold]];
  Print["Wrote ", o2]; Print["Wrote ", oz];
  <|"id" -> id, "cfg" -> cfg, "fitFA" -> fA, "fitFV" -> fV,
    "fa" -> fa, "fv" -> fv, "q2" -> q2, "q2All" -> q2All, "extraIdx" -> extra,
    "q2Plot" -> pl["q2"], "zPlot" -> pl["z"]|>];



(* ::Section:: *)
(* Run *)


(* Edit meson[...] below, then evaluate / run this script.
   Comment out a runMeson line to skip that meson.

   Per meson:
     dataFile, M          lattice JSON and parent mass
     tPlusA/V, MpA/V      pair threshold and pole mass (Mp* -> Null if pole = none)
     fit["fitXgamma"]     All, or an explicit list of xgamma points to include
     fit["FA"|"FV"]:
       pole       "none" | "simple" | "blaschke"
       nParams    N in Sum_{n=0}^{N-1} a_n phi_n(z)
       dFdz0      True -> improved BCL (dF/dz = 0 at z = -1)
       t0         "opt" | "zero_pole" | "pole" | {q2a, q2b}
                    opt       z(0) = -z(M^2)
                    zero_pole z(0) = -z(Mp^2)
                    pole      t0 = Mp^2
                    {q2a,q2b} z(q2a) = -z(q2b)
     plotQ2/plotZ     each: {x, y} ranges and legend corner

   Outputs: {id}_form_factors_vs_{q2,z}.pdf in the project root. *)

meson = <|
  "Ds" -> <|
    "dataFile" -> "inputs/form_factors/Frezzotti2023.json",
    "M" -> mass["Ds"],
    "tPlusA" -> (mass["D*0"] + mass["K+"])^2,
    "tPlusV" -> (mass["D0"] + mass["K+"])^2,
    "MpA" -> mass["Ds1(2460)"],
    "MpV" -> mass["Ds*"],
    "fit" -> <|
      "fitXgamma" -> All,
      "FA" -> <|
        "pole" -> "simple",
        "nParams" -> 2,
        "dFdz0" -> False,
        "t0" -> "opt"
      |>,
      "FV" -> <|
        "pole" -> "simple",
        "nParams" -> 2,
        "dFdz0" -> True,
        "t0" -> "opt"
      |>
    |>,
    "plotQ2" -> <|
      "x" -> {-0.15, 3.9}, "y" -> {-0.01, 0.16},
      "legend" -> {Left, Top}
    |>,
    "plotZ" -> <|
      "x" -> {-0.7, 0.3}, "y" -> {-0.35, 0.55},
      "legend" -> {Right, Top}
    |>
  |>,
  "D+" -> <|
    "dataFile" -> "inputs/form_factors/Desiderio2021.json",
    "M" -> mass["D+"],
    "tPlusA" -> (mass["D*0"] + mass["Pi+"])^2,
    "tPlusV" -> (mass["D0"] + mass["Pi+"])^2,
    "MpA" -> Null,
    "MpV" -> mass["D*0"],
    "fit" -> <|
      "fitXgamma" -> {0.1, 0.2, 0.3},
      "FA" -> <|
        "pole" -> "none",
        "nParams" -> 2,
        "dFdz0" -> False,
        "t0" -> "opt"
      |>,
      "FV" -> <|
        "pole" -> "none",
        "nParams" -> 2,
        "dFdz0" -> True,
        "t0" -> "opt"
      |>
    |>,
    "plotQ2" -> <|
      "x" -> {-0.14, 3.5}, "y" -> {-0.01, 0.19},
      "legend" -> {Left, Top}
    |>,
    "plotZ" -> <|
      "x" -> {-0.28, 0.28}, "y" -> {-0.01, 0.19},
      "legend" -> {Right, Top}
    |>
  |>
|>;

runMeson["Ds", meson["Ds"]];
runMeson["D+", meson["D+"]];



