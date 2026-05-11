function[Ec,dEc,error]=solveEc(x,N,Ec,Efn,Efp,Nd,Na,boundary,L,T,epsr)
q=1.6e-19;
eps0=8.852e-12;
eps=epsr*eps0;
kB=8.617e-5;
VT=kB*T;
Nc=1.0e18;
Nv=1.0e19;
Eg=2;

%保證為column vector
Ec=Ec(:);
Efn=Efn(:);
Efp=Efp(:);
Nd=Nd(:);
Na=Na(:);

dx=(L/(N-1))*1.0e-9;
Nc_m=Nc*1.0e6;
Nv_m=Nv*1.0e6;
Nd_m=Nd*1.0e6;
Na_m=Na*1.0e6;
n=Nc_m.*exp((Efn-Ec)/VT);
p=Nv_m.*exp((Ec-Eg-Efp)/VT);
J=spalloc(N,N,3*N);
f=zeros(N,1);
J(1,1)=1; f(1)=Ec(1)-boundary(1);
J(N,N)=1; f(N)=Ec(N)-boundary(2);
k=q/eps;

for i=2:N-1
    f(i)=(Ec(i+1)-2*Ec(i)+Ec(i-1))/dx^2-k*(p(i)-n(i)+Nd_m(i)-Na_m(i));
    dn_dEc=-n(i)/VT;
    dp_dEc=p(i)/VT;
    J(i,i-1)=1/dx^2;
    J(i,i)=-2/dx^2-k*(dp_dEc-dn_dEc);
    J(i,i+1)=1/dx^2;
end
dEc=-(J\f);
dEc(dEc>0.05)=0.05;
dEc(dEc<-0.05)=-0.05;
Ec=Ec+dEc;
error=max(abs(dEc));
Ec=Ec';
end