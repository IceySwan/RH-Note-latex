S = {{s11,s12,s13},{s21,s22,s23},{s31,s32,s33}};
H1 = DiagonalMatrix[{0,0,1}]; H2 = DiagonalMatrix[{1,1,0}];
E4 = DiagonalMatrix[{e,e,1/e}];
Pp = H2 + E4 . S . Inverse[E4] . H1;
JmInv = Inverse[E4] . Inverse[S] . E4; (* Jm^-1 Jp with Jp=I *)
JpInv = IdentityMatrix[3];
cands = {
  JmInv . H1 + JpInv . H2,
  JmInv . H2 + JpInv . H1,
  JpInv . H1 + JmInv . H2,
  JpInv . H2 + JmInv . H1,
  H1 . JmInv + H2 . JpInv,
  H2 . JmInv + H1 . JpInv,
  H1 . JpInv + H2 . JmInv,
  H2 . JpInv + H1 . JmInv
};
Do[
  Print["cand ", k, " det=", Simplify[Det[cands[[k]]]], " G=", Simplify[cands[[k]] . Pp]];
, {k,1,Length[cands]}];