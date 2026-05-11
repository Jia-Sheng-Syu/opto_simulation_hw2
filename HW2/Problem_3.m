N=201;
L=200;
x=linspace(0,L,N);
T=300;
epsr=10;
Eg=2;
Nd=zeros(1,N);
Na=zeros(1,N);
Nd(x<100)=1.0e18;
Na(x>=100)=1.0e18;
Efn=zeros(1,N);
Efp=zeros(1,N);
boundary=[0,0];
Ec=linspace(boundary(1),boundary(2),N);
max_iteration=1000; 
tolerance=1.0e-6;
for iteration=1:max_iteration
    [Ec,dEc,error]=solveEc(x,N,Ec,Efn,Efp,Nd,Na,boundary,L,T,epsr);     
    if error<tolerance
        break;
    end
end
kB=8.617e-5;
VT=kB*T;
Nc=1.0e18;
Nv=1.0e19;
Ec = reshape(Ec, size(x)); 
n=Nc*exp((Efn-Ec)/VT);
p=Nv*exp((Ec-Eg-Efp)/VT);
Ev=Ec-Eg;
figure(5);
subplot(2,1,1);
plot(x,Ec,'b-','LineWidth',2); hold on;
plot(x,Ev,'b--','LineWidth',2);
plot(x,Efn,'r-','LineWidth',1.5);
plot(x,Efp,'g-','LineWidth',1.5);
xlabel('Position(nm)');
ylabel('Energy(eV)');
title('Problem 3-Band Diagram')
legend('E_{c}','E_{v}','E_{fn}','E_{fp}');
grid on;

subplot(2,1,2);
semilogy(x,n,'r-','LineWidth',2); hold on;
semilogy(x,p,'g-','LineWidth',2);
xlabel('Position (nm)'); 
ylabel('Carrier Density (cm^{-3})');
title('Problem 3-Carrier Concentration');
legend('Electron (n)', 'Hole (p)');
grid on;