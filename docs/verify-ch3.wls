Clear[z, q, r, x, t, Q, U, V, R, s3];
s3 = {{1,0},{0,-1}};
Q = {{0, q[x,t]}, {r[x,t], 0}};
U = I z s3 + Q;
cands = {
  2 z Q - I (Q.Q + D[Q,x]) . s3,
  2 z Q + I (Q.Q + D[Q,x]) . s3,
  -2 z Q - I (Q.Q + D[Q,x]) . s3,
  -2 z Q + I (Q.Q + D[Q,x]) . s3
};
Do[
  V = -2 I z^2 s3 + cands[[k]];
  zc = Simplify[D[U,t] - D[V,x] + U.V - V.U];
  Print["candidate ", k, " z^0 = ", Simplify[Coefficient[zc,z,0]]];
  Print["candidate ", k, " z^1 = ", Simplify[Coefficient[zc,z,1]]];
, {k,1,4}];
Print["Q.Q = ", Q.Q];