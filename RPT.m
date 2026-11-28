% Author:Taofiq O. Amoloye, ORCID: https://orcid.org/0000-0002-9504-9717
% Date: 28 November 2026
%
% About: This Matlab script evaluates the verification of the Residuals of
% the quasi-potential stream function simplification of the Navier-Stokes problem 
% provided by the Refined Potential Flow Theory. It accompanies the paper "An 
% exposition on some viscosity dependent issues in refined potential flow theory" 
% by Taofiq Omoniyi Amoloye, Leke Thaddeus Oladimeji, Mahmoud Adnan Hayajnh, 
% Olalekan Adebayo Olayemi, and Abdulfatai Olanrewaju Sulaiman which is under 
% consideration for publication by Transport Phenomena (De Gruyter Brill).  `

%% Initialization
clear
clc
fs = 'FontSize';
fss = 16; % font size, in 'pt'
fn = 'FontName';
fnn = 'Times';
%% Inputs
R=0.047;%[m], Radius of the Cylinder
nu=1.46069E-05;%[m^2/s]
Rey=3900;% Reynolds number
Vinf=Rey*nu/(2*R);%[m/s]
sgma=0;% \sigma
Bta=1;% \beta
B=2*R; % Cylinder Span, [m]
G=6.67408* 10^(-11);%[m^3kg^-1s^-2]
m=1;%[kg]
mu_g=m*G;%[m^3s^-2]
t=75000*R/Vinf;%[s]
lambda=-1.19236*10^-5; %[kg/ms]
rhoinf=1.225;%[kg/m^3]
%% Flow Domain
theta_vec=-180*pi/180;%[rads], Tangential variable which locates the cylinder crest
varphi_vec=90*pi/180;%[rads], Azimuthal variable
r_vec=linspace(R,11*R,500)';%[m], Radial variable
[r,theta,varphi]=meshgrid(r_vec,theta_vec,varphi_vec);% Flow Domain
x=r.*cos(theta).*sin(varphi);%[m]
y=r.*sin(theta).*sin(varphi);%[m]
z=r.*cos(varphi);%[m]

%%% Cylinder Surface Coordinates
Xx=R.*cos(theta);%[m]
Y=R.*sin(theta);%[m]
Z=B.*cos(varphi)./2;%[m]
R=sqrt(Xx.^2+Y.^2+Z.^2);%[m], Cylinder surface coordinates in three-dimensions

%%% \eta and \Chi in \psi_vtsd. The parameterization employed here can be
%%% found in T. O. Amoloye, A Refined Potential Theory for the Incompressible Un-
%%% steady Subcritical-Reynolds number Flows on Canonical Bluff Bodies,
%%% Ph.D. thesis, Georgia Institute of Technology (2020), available at http:
%%% //hdl.handle.net/1853/64150
X=(-1).^ exp(-exp(0.1800000e7.* atan2(real(Xx), real(y))));% This is \Chi. 
Etta=(-1).^ exp(-exp(0.1800000e7.* atan2(real(Y), real(x))));% This is \eta. 

%% Outputs

%%% The quasi-potential stream function
[Kappa_pol]=Vinf.*Kappapol(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);

%%% Velocity field %%%%%%
%%% Cylindrical polar coordinates
[Vth_pol]=Vinf.*Vthpol(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Vr_pol]=Vinf.*Vrpol(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Vz_pol]=Vinf.*Vzpol(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
%%% Cartesian coordinates
[u_x]=Vinf.*ucart(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[u_y]=Vinf.*vcart(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[u_z]=Vinf.*wcart(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
%%
%%% Vorticity field in Cartesian coordinates
[Omg_x]=Vinf.*Omgx(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Omg_y]=Vinf.*Omgy(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Omg_z]=Vinf.*Omgz(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
%%
%%% Vorticity field in Cylindrical polar coordinates
[Omg_r]=Vinf.*Omgr(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Omg_th]=Vinf.*Omgth(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Omg_z_pol]=Vinf.*Omgz_pol(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
%%
%%%% Computation of Residuals
%%% Continuity Residual, Rc
[Rc]=Vinf.*ContPol(r,theta,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);

%%
%%%% Momentum/Pressure Residuals, Rm
%%% Rm,1
[Rm_x_1]=Vinf.*ResMomx1(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Rm_y_1]=Vinf.*ResMomy1(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[Rm_z_1]=Vinf.*ResMomz1(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
%%%% Rm,3
Rm3x=u_y.*Omg_z-u_z.*Omg_y;
Rm3y=u_z.*Omg_x-u_x.*Omg_z;
Rm3z=u_x.*Omg_y-u_y.*Omg_x;
%%%% Rm,5
[LapKapp]=Vinf.*LapKappCart(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
[nabla_Sq_kappa]=Vinf.*nabSqKappa_cart(x,y,z,X,Etta,t,Vinf,nu,G,m,R,Bta,Rey,sgma);
Rm5=nabla_Sq_kappa-LapKapp;
%%      %%% Visualization %%% 
% To plot Fig.7a 
figure

plot(real(Vth_pol(1,:)./Vinf),(r(1,:)./R(1,1)-1),'rsq-','LineWidth',2)
hold on
plot(real(u_x(1,:))./Vinf,(r(1,:)./R(1,1)-1),'k--X','LineWidth',2)
grid on
ylabel('$(r-R)/R$','interpreter','latex');
xlabel('$V_{\theta}/V_{\infty},~V_{\tilde{x}}/V_{\infty}$','interpreter','latex');
set(gca,fs,fss,fn,fnn);
%%        To reproduce Figs.18-22 in the z=0 plane in Appendix C
figure
plot(real(Rc(1,:)).*2.*0.047./Vinf,(r(1,:)./R(1,1)-1),'r-','LineWidth',2)
grid on
ylabel('$(r-R)/R$','interpreter','latex');
xlabel('$(\nabla \cdot \mathbf{V}(r,\theta,z))D/V_{\infty}$','interpreter','latex');
set(gca,fs,fss,fn,fnn);
% 
figure
Mn=1;
subplot(2,2,Mn)
plot(real(Rm_x_1(1,:))./Vinf^2,(r(1,:)./R(1,1)-1),'r-','LineWidth',2)
hold on
plot(real(Rm_y_1(1,:))./Vinf^2,(r(1,:)./R(1,1)-1),'k-','LineWidth',2)
plot(real(Rm_z_1(1,:))./Vinf^2,(r(1,:)./R(1,1)-1),'b-','LineWidth',2)
grid on
xlabel('$\left[\frac{\partial\mathbf{V}}{\partial t}-\nabla\left(\frac{\partial \tilde{\kappa}}{\partial t}\right)\right]/V^2_{\infty}$','interpreter','latex');
set(gca,fs,fss,fn,fnn);

Mn=2;
subplot(2,2,Mn)
plot(real(Rm3x(1,:))./Vinf^2,(r(1,:)./R(1,1)-1),'r-sq','LineWidth',1)
hold on
plot(real(Rm3x(1,:))./Vinf^2,(r(1,:)./R(1,1)-1),'k-x','LineWidth',1)
plot(real(Rm3x(1,:))./Vinf^2,(r(1,:)./R(1,1)-1),'b-^','LineWidth',1)
grid on
xlabel('$\left(\mathbf{V} \times \omega \right)/V^2_{\infty}$','interpreter','latex');
set(gca,fs,fss,fn,fnn);

Mn=3;
subplot(2,2,Mn)
plot(real(Omg_x(1,:)).*2.*0.047./Vinf,(r(1,:)./R(1,1)-1),'r-o','LineWidth',1)
hold on
plot(real(Omg_y(1,:)).*2.*0.047./Vinf,(r(1,:)./R(1,1)-1),'k-+','LineWidth',1)
plot(real(Omg_z(1,:)).*2.*0.047./Vinf,(r(1,:)./R(1,1)-1),'b->','LineWidth',1)
grid on
ylabel('$(r-R)/R$','interpreter','latex');
xlabel('$\omega D/V_{\infty}$','interpreter','latex');
set(gca,fs,fss,fn,fnn);

Mn=4;
subplot(2,2,Mn)
plot(real(Rm5(1,:)).*2.*0.047./Vinf,(r(1,:)./R(1,1)-1),'r-','LineWidth',2)
grid on
xlabel('$(\nabla^2\tilde{\kappa}(x,y,z)-\nabla \cdot \mathbf{V}(x,y,z))D/V_{\infty}$','interpreter','latex');
set(gca,fs,fss,fn,fnn);

%%     To reproduce Figs.23-25 in other z planes in Appendix C
% %%
% figure
% plot(real(Rc(1,13:500)).*2.*0.047./Vinf,(r(1,13:500)./R(1,13)-1),'r-','LineWidth',2)
% grid on
% ylabel('$(r-R)/R$','interpreter','latex');
% xlabel('$(\nabla \cdot \mathbf{V}(r,\theta,z))D/V_{\infty}$','interpreter','latex');
% set(gca,fs,fss,fn,fnn);
%
% figure
% Mn=1;
% subplot(2,2,Mn)
% plot(real(Rm_x_1(1,13:500))./Vinf^2,(r(1,13:500)./R(1,13)-1),'r-','LineWidth',2)
% hold on
% plot(real(Rm_y_1(1,13:500))./Vinf^2,(r(1,13:500)./R(1,13)-1),'k-','LineWidth',2)
% plot(real(Rm_z_1(1,13:500))./Vinf^2,(r(1,13:500)./R(1,13)-1),'b-','LineWidth',2)
% grid on
% xlabel('$\left[\frac{\partial\mathbf{V}}{\partial t}-\nabla\left(\frac{\partial \tilde{\kappa}}{\partial t}\right)\right]/V^2_{\infty}$','interpreter','latex');
% set(gca,fs,fss,fn,fnn);
% 
% Mn=2;
% subplot(2,2,Mn)
% plot(real(Rm3x(1,13:500))./Vinf^2,(r(1,13:500)./R(1,13)-1),'r-sq','LineWidth',1)
% hold on
% plot(real(Rm3x(1,13:500))./Vinf^2,(r(1,13:500)./R(1,13)-1),'k-x','LineWidth',1)
% plot(real(Rm3x(1,13:500))./Vinf^2,(r(1,13:500)./R(1,13)-1),'b-^','LineWidth',1)
% grid on
% xlabel('$\left(\mathbf{V} \times \omega \right)/V^2_{\infty}$','interpreter','latex');
% set(gca,fs,fss,fn,fnn);
% 
% Mn=3;
% subplot(2,2,Mn)
% plot(real(Omg_x(1,13:500)).*2.*0.047./Vinf,(r(1,13:500)./R(1,13)-1),'r-o','LineWidth',1)
% hold on
% plot(real(Omg_y(1,13:500)).*2.*0.047./Vinf,(r(1,13:500)./R(1,13)-1),'k-+','LineWidth',1)
% plot(real(Omg_z(1,13:500)).*2.*0.047./Vinf,(r(1,13:500)./R(1,13)-1),'b->','LineWidth',1)
% grid on
% ylabel('$(r-R)/R$','interpreter','latex');
% xlabel('$\omega D/V_{\infty}$','interpreter','latex');
% set(gca,fs,fss,fn,fnn);
% 
% Mn=4;
% subplot(2,2,Mn)
% plot(real(Rm5(1,13:500)).*2.*0.047./Vinf,(r(1,13:500)./R(1,13)-1),'r-','LineWidth',2)
% grid on
% xlabel('$(\nabla^2\tilde{\kappa}(x,y,z)-\nabla \cdot \mathbf{V}(x,y,z))D/V_{\infty}$','interpreter','latex');
% set(gca,fs,fss,fn,fnn);
% 
