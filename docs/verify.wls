(* Independent checks for RH-Note review. Run: wolframscript -file docs/verify.wls *)
$Assumptions = {z \[Element] Complexes, x \[Element] Reals, t \[Element] Reals};
s1 = {{0, 1}, {1, 0}}; s2 = {{0, -I}, {I, 0}}; s3 = {{1, 0}, {0, -1}};
comm[A_, B_] := A . B - B . A;
Print["=== Ch2: Lax pair and zero curvature ==="];
P = {{0, q[x, t]}, {-Conjugate[q[x, t]], 0}};
Q0 = I Abs[q[x, t]]^2 s3 + I {{0, D[q[x, t], x]}, {D[Conjugate[q[x, t]], x], 0}};
Q = Q0 + 2 z P;
U = -I z s3 + P; V = -2 I z^2 s3 + Q;
zc = Simplify[D[U, t] - D[V, x] + comm[U, V]];
Print["Zero curvature residual (should vanish on NLS): ", Simplify[zc /. {D[q[x,t],t] -> I (D[q[x,t],{x,2}] + 2 q[x,t] Abs[q[x,t]]^2), D[Conjugate[q[x,t]],t] -> -I (D[Conjugate[q[x,t]],{x,2}] + 2 Conjugate[q[x,t]] Abs[q[x,t]]^2)}]];
Print["Volterra kernel e^{-iz(x-y)s3} P e^{iz(x-y)s3} = ", Simplify[MatrixExp[-I z (x-y) s3] . P . MatrixExp[I z (x-y) s3]]];
J1 = {{a, b}, {c, d}};
Print["[s3,J1] = ", comm[s3, J1]];
Print["i[s3,J1] = P implies b = ", Solve[Thread[Flatten[I comm[s3,J1] == P] /. {q[x,t]->q}], {b,c,d}, Reals]];
Print["q = 2 I b? ", Simplify[(2 I b) /. Solve[Thread[Flatten[I comm[s3,J1] == {{0,q},{-Conjugate[q],0}}]], {b,c}, Reals]]];

Print["=== Ch4: 3x3 zero curvature and R sign ==="];
L = DiagonalMatrix[{-1,-1,1}];
Q3 = {{0,0,p[x,t]},{0,0,q[x,t]},{-r1[x,t],-r2[x,t],0}};
Rtry = -2 z Q3 + I (Q3 . Q3 + D[Q3,x]) . L;
U3 = -I z L + Q3; V3 = 2 I z^2 L + Rtry;
zc3 = Simplify[D[U3,t] - D[V3,x] + comm[U3,V3]];
Print["Coefficient of z^0 (should be 3x3 equations): ", Simplify[zc3]];
Print["Coefficient of z^1: ", Simplify[Coefficient[zc3,z,1]]];
Print["R with +2 z Q residual: ", Simplify[(D[U3,t]-D[V3,x]+comm[U3,V3]) /. Rtry -> (2 z Q3 + I (Q3.Q3+D[Q3,x]).L)]];

Print["=== Ch4: Q^dagger relation candidates ==="];
Qloc = {{0,0,p},{0,0,q},{-r1,-r2,0}} /. {r1 -> a Conjugate[p] + b Conjugate[q], r2 -> Conjugate[b] Conjugate[p] + d Conjugate[q]};
A1a = {{a,b},{Conjugate[b],d}}; A1b = {{a,Conjugate[b]},{b,d}};
M0a = ArrayFlatten[{{A1a, ConstantArray[0,{2,1}]},{ConstantArray[0,{1,2}], {{1}}}}];
M0b = ArrayFlatten[{{A1b, ConstantArray[0,{2,1}]},{ConstantArray[0,{1,2}], {{1}}}}];
Print["Q^dag + M0a Q M0a^-1 (A1=[[a,b],[b*,d]]): ", Simplify[ConjugateTranspose[Qloc] + M0a . Qloc . Inverse[M0a]]];
Print["Q^dag + M0b Q M0b^-1 (A1=[[a,b*],[b,d]]): ", Simplify[ConjugateTranspose[Qloc] + M0b . Qloc . Inverse[M0b]]];
Print["Q^dag + M0a Conjugate[Qloc] M0a^-1: ", Simplify[ConjugateTranspose[Qloc] + M0a . Conjugate[Qloc] . Inverse[M0a]]];

Print["=== Ch5: Y diagonalization and reconstruction sign ==="];
Y = {{1, I qp/z}, {I Conjugate[qp]/z, 1}};
X = {{I k, qp}, {-Conjugate[qp], -I k}};
lam = Sqrt[k^2 + q0^2];
Print["X Y - Y (i lam s3): ", Simplify[(X . Y - Y . (I lam s3)) /. qp Conjugate[qp] -> q0^2]];
Print["det Y: ", Simplify[Det[Y] /. qp Conjugate[qp] -> q0^2]];
J1h = {{a,b},{c,d}};
Print["i/2 [J1,s3] = Q: ", Simplify[I/2 comm[J1h,s3]]];
Print["solution b = ", Solve[Thread[Flatten[I/2 comm[J1h,s3] == {{0,q},{-Conjugate[q],0}}]], {b,c}]];
Print["q from b: ", Simplify[q /. Solve[I/2 comm[J1h,s3] == {{0,q},{-Conjugate[q],0}}, {b,c}][[1]] /. b -> -I q]];