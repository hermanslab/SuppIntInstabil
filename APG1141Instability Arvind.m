clear all
close all
clc
%Properties of ferrofluid and glycerol
%Change the property of ferrofluid for different cases
d0=0.00181; % diameter of antitube at any cross-section
Dc=0.0044; % diameter of the cavity
muh=1.1;       % dynamic viscocity of antitube fluid
muf=11;    % dynamic viscocity of ferrofluid
rhoh=1260;
rhof=1091;
QQ=681*(1.66*10^-11); %Flow rate in ul/min;
bb=muh/muf; %Viscosity Ratio
W=0.006; %Seperation between magnets
LL=0.040; %Length of channel at no flow, flat part
mu_0=4*pi*10^-7; %Magnetic Permeability
sigma=0.0112888;    %Surface Tension
Mr=1.26/(mu_0);   %Remenant Magnetisation of magnets
Ms=(15*10^-3)/mu_0;% saturation magnetisation of ferrofluid
chi=0.364; %Magnetic Susceptibility



%Length Scales
ld_linear=(((pi*muh*QQ*W^2)/(2*mu_0*chi*(1+chi)*Mr^2))^(0.20)); %Length Scale with linear magnetic media

ls=((8*muh*QQ)/(sigma*pi))^(0.5); %Length Scale with surface tension



%%
%Polynomial fit to the Magnetisation curve M(H). See supplementary material of  https://advanced.onlinelibrary.wiley.com/doi/abs/10.1002/adfm.202411811
p=zeros(11,1);
p(1,1) = -2.8839
p(2,1) = 23.112
p(3,1) = -79.877
p(4,1) = 155.83
p(5,1) = -188.62
p(6,1) = 146.7
p(7,1) = -73.447
p(8,1) = 23.095
p(9,1) =  -4.3216
p(10,1) = 0.43844
p(11,1) = 0.00021149




%%
%Calculating deformation (radius h along the length of the flow) of channel for a given flow rate
nx=100000;
dx=LL/(nx-1);
Dpredict=(0.00228);
D_min_Linear= (1/((2)^0.33))*(((sigma*pi*pi*W*W)/(mu_0*chi*(chi+1)*Mr^2))^0.33);
Dpredict=D_min_Linear;
h=zeros(nx,1);
% Area=zeros(1000,1);
h(:,1)=Dpredict/(2);
for i=1:nx
    x(i,1)=(i-1)*dx;
    xnondim(i,1)=x(i,1)/LL;
end

for i=nx:-1:2

    D=2*h(i,1);
    a1=((1/64)*((((Dc/D)^4)-1)-((2)*(((Dc/D)^4)-((2*((Dc/D)^2)))+((2)*(log((Dc/D))))+1))));
    a2=(-((Dc/D)^2)+(2*(log(Dc/D)))+1)*(1/16);
    a3=(1-((Dc/D)^2)+(2*(log((Dc/D)))))*(1/4);
    a4=((a2*a3)/a1)+log(Dc/D);

    beta(i)=1+((4*(bb))*a4);

    A0=0;
    B01=0;
    B02=0;
    for m=1:11
        addA=(p(m,1))*(((4*mu_0*Mr*h(i))/(pi*W))^(11-m));
        A0=A0+addA;
        addB1=p(m,1)*(((4*mu_0*Mr*h(i))/(pi*W))^(11-m));
        B01=B01+addB1;
        addB2=p(m,1)*(11-m)*(((4*mu_0*Mr*h(i))/(pi*W))^(10-m));
        B02=B02+addB2;
    end

    AA=A0*((4*Mr)/(pi*W)); %Functions of magnetic field at the interface
    BB=B01*B02*((4*(mu_0^0)*Mr)/(pi*W));%Functions of magnetic field at the interface
    C=sigma/((h(i))^2);

    h(i-1)=h(i)+(((8*dx*muh*QQ)/(pi*((h(i))^4)*beta(i)*(AA+BB-C)))); %radius profile
end

figure(5)
plot(x+(0.005),2.*h(1:nx),'*y')
%plot(z+(0.0035/LL),2.*h(1:nx),'*y')
Areafinal=3.14*(h.*h);
VolumeInit=((3.14*d0*d0)/4)*LL; %Initial Volume of glycerol
Volumefinal=(sum(Areafinal))*dx; %Final volume
Residual=VolumeInit-Volumefinal  % Residual volume
Residual_Percentage=((VolumeInit-Volumefinal)/VolumeInit)*100 % Should be less than 0.5%



hmin=min(h);

Stability_lin=hmin-(D_min_Linear/2)

% Stability negative means unstable
% Stability =0 means  marginally stable
% Stability positive means stable state
% For the Stability = 0, the marginal state, we adjust flow rate QQ such
% that the Residual_Percentage is less than 1%. This means the volume of
% ferrofluid is conserved with-in 0.5%. This gives a relation between R0 and QQ