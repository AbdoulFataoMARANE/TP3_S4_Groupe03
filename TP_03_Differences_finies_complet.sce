// TP03 MN2 - S4 - Differences finies (Scilab 6.x)
// Adapte du squelette et des codes de reference du CM03 (Dr B. LEYE),
// avec l'aide d'une IA (Claude) : a declarer dans le README.
// Lancer dans Scilab : exec("TP_03_Differences_finies_complet.sce",-1)
// Sans interface graphique : GRAPHIQUES=%f; avant exec.
clc;
if exists("GRAPHIQUES")==0 then GRAPHIQUES=%t; end
ici=get_absolute_file_path("TP_03_Differences_finies_complet.sce");
sortie=ici+"resultats_TP03"+filesep(); if ~isdir(sortie) then mkdir(sortie); end

// ================= FONCTIONS =================
function [x,U,rho]=poisson1d(N,f,alpha,beta)
    if N<3 | N<>floor(N) then error("N doit etre un entier >=3"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    A=2*eye(n,n)-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
    b=h^2*f(x(2:N));
    b(1)=b(1)+alpha; b($)=b($)+beta;   // bords : pas de h^2
    Uint=A\b;
    U=[alpha;Uint;beta];
    rho=norm((A*Uint-b)/h^2,%inf);     // residu algebrique
endfunction

function [x,U,r,histoire,dt]=chaleurFTCS(N,T,rcible,epsilon)
    if N<3 | N<>floor(N) | T<=0 | rcible<=0 then error("donnees invalides"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(rcible*h^2)); dt=T/m; r=dt/h^2;
    U=sin(%pi*x)+epsilon*sin((N-1)*%pi*x); U(1)=0; U($)=0;
    histoire=zeros(m+1,2); histoire(1,:)=[0,norm(U,%inf)];
    for j=1:m
        Un=U;   // tableau distinct : mise a jour simultanee
        Un(2:N)=U(2:N)+r*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        Un(1)=0; Un($)=0; U=Un;
        histoire(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction

function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
    if N<3 | N<>floor(N) | T<=0 | nucible<=0 then error("donnees invalides"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(nucible*h)); dt=T/m; nu=dt/h;
    U0=g(x);
    if or(size(U0)<>[N+1,1]) then error("g : colonne de N+1 valeurs"); end
    if max(abs(U0([1,$])))>1d-12 then error("g incompatible avec les bords"); end
    U0(1)=0; U0($)=0;
    W=zeros(N+1,m+1); W(:,1)=U0;
    H=zeros(m+1,2); H(1,:)=[0,norm(U0,%inf)];
    // premier pas avec le facteur 1/2 (vitesse initiale nulle)
    U=U0; U(2:N)=U0(2:N)+0.5*nu^2*(U0(1:N-1)-2*U0(2:N)+U0(3:N+1));
    W(:,2)=U; H(2,:)=[dt,norm(U,%inf)]; ancien=U0;
    for j=2:m
        nouveau=zeros(N+1,1);
        nouveau(2:N)=2*U(2:N)-ancien(2:N)+nu^2*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        ancien=U; U=nouveau;
        W(:,j+1)=U; H(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction

// ================= Q1-Q2 : TESTS =================
deff("y=zero(x)","y=zeros(x)");
deff("y=deux(x)","y=2*ones(x)");
for N=[4 10 20]
    [x,U,rho]=poisson1d(N,zero,1,3);  assert_checktrue(norm(U-(1+2*x),%inf)<1d-10);
    [x,U,rho]=poisson1d(N,deux,0,1);  assert_checktrue(norm(U-(2*x-x.^2),%inf)<1d-10);
end
// Transfert : u=1+2x+sin(2 pi x) => f=4 pi^2 sin(2 pi x), alpha=1, beta=3
deff("y=ftr(x)","y=4*%pi^2*sin(2*%pi*x)");
tr=[];
for N=[20 40 80]
    [x,U,rho]=poisson1d(N,ftr,1,3);
    tr=[tr; N, norm(U-(1+2*x+sin(2*%pi*x)),%inf)];
end
csvWrite(tr,sortie+"poisson_transfert.csv");
mprintf("Transfert Q2 (N, Einf)\n"); disp(tr);

// ================= Q3-Q4 : ORDRE DE POISSON =================
deff("y=source(x)","y=%pi^2*sin(%pi*x)");
Ns=[20 40 80]; tabP=zeros(3,6);   // N, h, Einf, E2h, p, rho
for j=1:3
    N=Ns(j); [x,U,rho]=poisson1d(N,source,0,0); er=U-sin(%pi*x);
    tabP(j,:)=[N, 1/N, norm(er,%inf), sqrt(sum(er(2:N).^2)/N), %nan, rho];
end
tabP(1:2,5)=log(tabP(1:2,3)./tabP(2:3,3))/log(2);
csvWrite(tabP,sortie+"poisson_convergence.csv");
mprintf("Poisson (N, h, Einf, E2h, p, rho)\n"); disp(tabP);

// ================= Q5-Q7 : DIFFUSION =================
[x,U,r,H,dt]=chaleurFTCS(4,0.4/16,0.4,0);
assert_checktrue(abs(U(3)-0.765685424949238)<1d-12);
// Q6 : simultanee (0.36) contre mise a jour en place (erronee)
V=[0;0;1;0;0]; S=V;
for p=1:2
    Sn=S; Sn(2:4)=S(2:4)+0.4*(S(1:3)-2*S(2:4)+S(3:5)); S=Sn;
    for i=2:4, V(i)=V(i)+0.4*(V(i-1)-2*V(i)+V(i+1)); end
end
mprintf("Centre apres 2 pas : simultanee %f ; en place %f\n",S(3),V(3));
x20=(0:20)'/20; profils=[x20,sin(%pi*x20)];
for T=[0.025 0.05 0.1]
    [x,U,r,H,dt]=chaleurFTCS(20,T,0.4,0);
    assert_checktrue(abs(H($,1)-T)<1d-12 & min(U)>-1d-12 & max(U)<=1+1d-12);
    profils=[profils,U];
end
exactT=exp(-%pi^2*0.1)*sin(%pi*x20);
csvWrite([profils,exactT],sortie+"chaleur_profils.csv");

// ================= Q8-Q9 : STABILITE =================
[x,Us,rs,Hs,dts]=chaleurFTCS(20,0.1,0.4,1d-6);
[x,Ui,ri,Hi,dti]=chaleurFTCS(20,0.1,0.6,1d-6);   // CONTRE-EXEMPLE INSTABLE
Gs=1-4*rs*sin(19*%pi/40)^2; Gi=1-4*ri*sin(19*%pi/40)^2;
mprintf("Stable   : m=%d r=%f G19=%f norme finale=%e\n",size(Hs,1)-1,rs,Gs,Hs($,2));
mprintf("Instable : m=%d r=%f G19=%f norme finale=%e\n",size(Hi,1)-1,ri,Gi,Hi($,2));
csvWrite(Hs,sortie+"FTCS_stable.csv"); csvWrite(Hi,sortie+"FTCS_instable.csv");
tabC=zeros(3,5);   // N, r, dt, Einf, p
for j=1:3
    N=Ns(j); [x,U,r,H,dt]=chaleurFTCS(N,0.1,0.4,0);
    tabC(j,:)=[N, r, dt, norm(U-exp(-%pi^2*0.1)*sin(%pi*x),%inf), %nan];
end
tabC(1:2,5)=log(tabC(1:2,4)./tabC(2:3,4))/log(2);
csvWrite(tabC,sortie+"chaleur_convergence.csv");
mprintf("Chaleur (N, r, dt, Einf, p)\n"); disp(tabC);

// ================= Q11-Q12 : ONDES =================
deff("y=mode1(x)","y=sin(%pi*x)");
[x,U,nu,H,dt,W]=ondes1d(4,0.2,0.8,mode1);
assert_checktrue(abs(U(3)-0.81254834)<1d-8 & and(size(W)==[5 2]));
[x,U,nu,H,dt,W]=ondes1d(20,0.4,0.8,zero);
assert_checktrue(max(abs(W))==0);
tabO=zeros(3,6);   // N, h, dt, nu, Einf, p
for j=1:3
    N=Ns(j); [x,U,nu,H,dt,W]=ondes1d(N,0.4,0.8,mode1);
    tabO(j,:)=[N, 1/N, dt, nu, norm(U-cos(%pi*0.4)*sin(%pi*x),%inf), %nan];
end
tabO(1:2,6)=log(tabO(1:2,5)./tabO(2:3,5))/log(2);
csvWrite(tabO,sortie+"ondes_convergence.csv");
mprintf("Ondes (N, h, dt, nu, Einf, p)\n"); disp(tabO);
xm=(0:80)'/80; modes=[xm,sin(%pi*xm)];
for T=[0.25 0.5 0.75]
    [x,U,nu,H,dt,W]=ondes1d(80,T,0.8,mode1); modes=[modes,U];
end
csvWrite(modes,sortie+"ondes_mode.csv");

// ================= Q13 : IMPULSION =================
deff("y=pulse(x)","y=max(1-((x-0.5)/0.12).^2,0).^3");
deff("y=pulse04(x)","y=max(1-((x-0.4)/0.12).^2,0).^3");
xp=(0:200)'/200; P=[xp,pulse(xp)]; Pex=pulse(xp); errP=[];
for T=[0.05 0.1 0.15 0.2]
    [x,U,nu,H,dt,W]=ondes1d(200,T,0.8,pulse);
    ex=0.5*(pulse(x-T)+pulse(x+T));
    P=[P,U]; Pex=[Pex,ex]; errP=[errP; T, norm(U-ex,%inf)];
end
// Centre 0.4 : support [0.28,0.52]. Le front gauche touche x=0 a t=0.28,
// donc la formule directe n'est valable que jusqu'a 0.28. Derniere date : 0.25.
P04=[xp,pulse04(xp)]; err04=[];
for T=[0.05 0.1 0.15 0.25]
    [x,U,nu,H,dt,W]=ondes1d(200,T,0.8,pulse04);
    ex=0.5*(pulse04(x-T)+pulse04(x+T));
    P04=[P04,U]; err04=[err04; T, norm(U-ex,%inf)];
end
csvWrite(P,sortie+"ondes_impulsion.csv");
csvWrite(errP,sortie+"ondes_impulsion_erreur.csv");
csvWrite(P04,sortie+"ondes_impulsion_04.csv");
csvWrite(err04,sortie+"ondes_impulsion_04_erreur.csv");
mprintf("Impulsion 0.5 (T, erreur)\n"); disp(errP);
mprintf("Impulsion 0.4 (T, erreur)\n"); disp(err04);

// ================= Q14 : CONTRE-EXEMPLE ONDES =================
deff("y=pert(x)","y=sin(%pi*x)+1d-6*sin(39*%pi*x)");
[x,U,n1,O1,dt,W]=ondes1d(40,1,0.8,pert);
[x,U,n2,O2,dt,W]=ondes1d(40,1,1.1,pert);          // CONTRE-EXEMPLE INSTABLE
q=2-4*n2^2*sin(39*%pi/80)^2;                       // G^2 - q G + 1 = 0
G39=max(abs(roots(poly([1 -q 1],"z","coeff"))));
mprintf("Ondes : nu=%f norme=%e | nu=%f |G39|=%f norme=%e\n",n1,O1($,2),n2,G39,O2($,2));
csvWrite(O1,sortie+"ondes_stable.csv"); csvWrite(O2,sortie+"ondes_instable.csv");
mprintf("TP03_OK\n");

// ================= LES SIX FIGURES =================
if GRAPHIQUES then
    scf(1); clf();
    plot2d("ll",tabP(:,2),tabP(1,3)*(tabP(:,2)/tabP(1,2)).^2,5);
    plot2d("ll",tabP(:,2),tabP(:,3),-9);   // cercles : erreur
    xtitle("Poisson : erreur en fonction de h","h","Einf"); legend("pente 2","erreur",4); xgrid();
    scf(2); clf();
    plot2d("nl",Hs(:,1),Hs(:,2),2); plot2d("nl",Hi(:,1),Hi(:,2),5);
    xtitle("FTCS : norme maximale","t","norme max"); legend("stable r=0.4","INSTABLE r=0.6",2); xgrid();
    scf(3); clf();
    plot(profils(:,1),profils(:,2:5)); plot(x20,exactT,"ko");
    xtitle("Diffusion : profils","x","u"); legend("t=0","t=0.025","t=0.05","t=0.1","exacte t=0.1"); xgrid();
    scf(4); clf();
    subplot(1,2,1);
    plot2d("ll",tabO(:,2),tabO(1,5)*(tabO(:,2)/tabO(1,2)).^2,5);
    plot2d("ll",tabO(:,2),tabO(:,5),-9);   // cercles : erreur
    xtitle("Ondes : convergence","h","Einf"); legend("pente 2","erreur",4); xgrid();
    subplot(1,2,2); plot(modes(:,1),modes(:,2:5));
    xtitle("Mode propre","x","u"); legend("t=0","t=0.25","t=0.5","t=0.75"); xgrid();
    scf(5); clf();
    plot(xp,P(:,2:6)); plot(xp,Pex(:,5),"k--");
    xtitle("Impulsion et d''Alembert","x","u"); legend("t=0","t=0.05","t=0.1","t=0.15","t=0.2","exacte t=0.2"); xgrid();
    scf(6); clf();
    plot2d("nl",O1(:,1),O1(:,2),2); plot2d("nl",O2(:,1),O2(:,2),5);
    xtitle("Ondes : stabilite","t","norme max"); legend("stable nu=0.8","INSTABLE nu=1.1",2); xgrid();
    noms=["fig1_poisson","fig2_ftcs","fig3_diffusion","fig4_ondes_conv","fig5_impulsion","fig6_ondes_stab"];
    for k=1:6, xs2png(k,sortie+noms(k)+".png"); end
end
