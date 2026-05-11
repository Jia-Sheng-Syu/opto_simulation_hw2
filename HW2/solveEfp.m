function Efp=solveEfp(x,N,Ev,mup,boundary,L,T,NetRG)
kB=8.617e-5;
VT=kB*T;
q=1.6e-19;
Nv=1.0e19;
if nargin<8
    NetRG=zeros(N,1);
end
A=mup.*exp(Ev/VT);
F=spalloc(N,N,3*N);
b=zeros(N,1);
dx=L/(N-1)*1.0e-7;
phi_p1=exp(-boundary(1)/VT);
phi_pN=exp(-boundary(2)/VT);
F(1,1)=1;
b(1)=phi_p1;
F(N,N)=1;
b(N)=phi_pN;
for i=2:N-1
    A_plus=(A(i)+A(i+1))/2;
    A_minus=(A(i)+A(i-1))/2;
    F(i,i-1)=A_minus/dx^2;
    F(i,i)=-(A_plus+A_minus)/dx^2;
    F(i,i+1)=A_plus/dx^2;
    b(i)=-NetRG(i)/(VT*Nv);
end
phi_p=F\b;
Efp=-VT*log(phi_p);
end