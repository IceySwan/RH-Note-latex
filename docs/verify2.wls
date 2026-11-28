(* Ch5 sheet-swap scattering symmetry check *)
Clear[z, q0, qm, qp, s11, s12, s21, s22, S, Bm, Bp, w];
w = -q0^2/z;
Bm = {{0, qm}, {Conjugate[qm], 0}};
Bp = {{0, qp}, {Conjugate[qp], 0}};
S = {{s11, s12}, {s21, s22}};
Print["B^-1 S(w) B+ = ", Simplify[Inverse[Bm] . S . Bp]];
Print["with qm Conjugate[qm]=q0^2, qp Conjugate[qp]=q0^2:"];
Print[Simplify[Inverse[Bm] . S . Bp /. {qm Conjugate[qm] -> q0^2, qp Conjugate[qp] -> q0^2}]];
Print["Compare claimed: s11(z)=qm/qp s22(w), s12(z)=qp/Conjugate[qm] s21(w)"];

(* Ch4 jump matrix check: P+ = J+ H2 + J- H1, P- = H2 J+^-1 + H1 J-^-1, J- = J+ E S E^-1 *)
Clear[Jp, S4, E4, H1, H2, G];
H1 = DiagonalMatrix[{0,0,1}]; H2 = DiagonalMatrix[{1,1,0}];
E4 = DiagonalMatrix[{e,e,1/e}];
S4 = {{s11,s12,s13},{s21,s22,s23},{s31,s32,s33}};
Pp = Jp . H2 + Jp . E4 . S4 . Inverse[E4] . H1;
Pm = H2 . Inverse[Jp] + H1 . Inverse[E4] . Inverse[S4] . E4 . Inverse[Jp];
G = Simplify[Pm . Pp];
Print["Ch4 G = P^- P^+ = ", Simplify[G]];
Print["Compare claimed E(H1+H2 S)(H1+S^-1 H2)E^-1 = ", Simplify[E4 . (H1 + H2 . S4) . (H1 + Inverse[S4] . H2) . Inverse[E4]]];
Print["det P+ = ", Simplify[Det[Pp]/Det[Jp]]];
Print["det P- = ", Simplify[Det[Pm]*Det[Jp]]];