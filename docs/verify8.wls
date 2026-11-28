S = {{s11,s12,s13},{s21,s22,s23},{s31,s32,s33}};
H1 = DiagonalMatrix[{0,0,1}]; H2 = DiagonalMatrix[{1,1,0}];
E4 = DiagonalMatrix[{e,e,1/e}];
(* convention Jm = Jp E^-1 S E, Jp=I *)
Pp = H2 + Inverse[E4] . S . E4 . H1;
Pm = H2 + H1 . Inverse[E4] . Inverse[S] . E4;
Print["Pp=", Simplify[Pp]];
Print["Pp det=", Simplify[Det[Pp]]];
Print["Pm=", Simplify[Pm]];
Print["Pm det=", Simplify[Det[Pm]]];
G = Simplify[Pm . Pp];
Print["G=", G];
Print["G with detS=1 substituted s33->(1 - s13 s21 s32 + s13 s22 s31 + s12 s23 s31 - s11 s23 s32 + s12 s21 s33? )"];
(* Try to simplify using S^-1 formulas *)
Print["G simplified = ", Simplify[G]];