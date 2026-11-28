Clear[z,q0,qm,qp,s11,s12,s21,s22,S,Bm,Bp,s3,Qm,Qp];
s3={{1,0},{0,-1}}; Qm={{0,qm},{-Conjugate[qm],0}}; Qp={{0,qp},{-Conjugate[qp],0}};
Bm=Qm.s3; Bp=Qp.s3; S={{s11,s12},{s21,s22}};
Print[Simplify[Inverse[Bm].S.Bp]];
