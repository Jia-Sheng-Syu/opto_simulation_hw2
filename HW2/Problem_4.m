N=101;
L=100;
x=linspace(0,L,N);
dx_cm=(L/(N-1))*1.0e-7;
T=300;
kB=8.617e-5;
VT=kB*T;
q=1.6e-19;
epsr=10;
Eg=2;
Nc=1.0e18;
Nv=1.0e19;
ni2=Nc*Nv*exp(-Eg/VT);
mun=100*ones(1,N);
mup=20*ones(1,N);
B=1.0e-10;
Na=zeros(1,N);
Nd=zeros(1,N);
Na(x<=40)=1.0e18;
Nd(x>=60)=1.0e18;
V_list=0:0.1:2;
J_total=zeros(size(V_list));
figure(6);
for v_idx=1:length(V_list)
    V_app=V_list(v_idx);
    Efn_bound=[-V_app,0];
    Efp_bound=[-V_app,0];
    Ec_bound=[Efp_bound(1)+Eg,Efn_bound(2)+0];
    if v_idx==1
        Ec=linspace(Ec_bound(1),Ec_bound(2),N);
        Efn=linspace(Efn_bound(1),Efn_bound(2),N);
        Efp=linspace(Efp_bound(1),Efp_bound(2),N);
    else
        dV=V_app-V_list(v_idx-1);
        Ec=Ec-dV*linspace(1,0,N);
        Efn=Efn-dV*linspace(1,0,N);
        Efp=Efp-dV*linspace(1,0,N);
    end
    max_gummel=200;
    tolerance=1.0e-8;
    for iteration=1:max_gummel
        for p_iteration=1:200
            [Ec_new,dEc,error_p]=solveEc(x,N,Ec,Efn,Efp,Nd,Na,Ec_bound,L,T,epsr);
            Ec=Ec_new(:)';
            if error_p<1.0e-5
                break;
            end
        end
        n=Nc*exp((Efn-Ec)/VT);
        p=Nv*exp((Ec-Eg-Efp)/VT);
        NetRG=B*(n.*p-ni2);
        Efn_new=solveEfn(x,N,Ec,mun,Efn_bound,L,T,NetRG(:));
        Efn_new=Efn_new(:)';
        error_n=max(abs(Efn_new-Efn));
        Efn=Efn_new;
        Efp_new=solveEfp(x,N,Ec,mup,Efp_bound,L,T,NetRG(:));
        Efp_new=Efp_new(:)';
        error_h=max(abs(Efp_new-Efp));
        Efp=Efp_new;
        error_total=max([error_n,error_h]);
        if error_total<tolerance
            break;
        end
    end
    mid=round(N/2);
    Jn=mun(mid)*n(mid)*(Efn(mid+1)-Efn(mid-1))/(2*dx_cm);
    Jp=mup(mid)*p(mid)*(Efp(mid+1)-Efp(mid-1))/(2*dx_cm);
    J_total(v_idx)=(Jn+Jp)*q;
    if ismember(V_app,[0,1,1.5])
        subplot(2,2,find([0,1,1.5]==V_app));
        Ev=Ec-Eg;
        plot(x,Ec,'b-','LineWidth',2); hold on;
        plot(x,Ev,'b--','LineWidth',2);
        plot(x,Efn,'r-','LineWidth',1.5);
        plot(x,Efp,'g-','LineWidth',1.5);
        title(sprintf('V_{app}=%.1f V',V_app));
        xlabel('Position(nm)');
        ylabel('Energy(eV)');
        legend('E_{c}','E_{v}','E_{fn}','E_{fp}');
        grid on;
    end
end
subplot(2,2,4);
J_plot=abs(J_total); 
J_plot(J_plot<1e-12)=1e-12;
semilogy(V_list, J_plot,'k-o','LineWidth',2);
title('Problem 4.4');
xlabel('Applied Bias V_{app} (V)');
ylabel('Current Density J (A/cm^2)');
grid on;