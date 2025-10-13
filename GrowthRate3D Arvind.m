clear all
close all
clc

W=0.006;
mu_0=4*pi*10^-7; %Magnetic Permeability
sigma=0.0113;    %Surface Tension
Mr=1.26/(mu_0);   %Remenant Magnetisation of magnets
chi=0.36;    % Initial susceptibility of ferrofluid

D_min= ((sigma*pi*pi*W*W)/(2*mu_0*chi*(chi+1)*Mr*Mr))^(1/3);
%R_min=D_min/2;
eta_a=1.1;
beta=1.18; %calculated at R_min
Me=(16*mu_0*(chi*(chi+1))*Mr*Mr)/(pi*pi*W*W);
for i=1:50
    for j=1:60
        R(i,j)=0.02*j*D_min/2;
        RFix=0.000074;
        chi_v(i,j)=0.020*1*(j-1)*chi;
        Me_v(i,j)=(16*mu_0*(chi_v(i,j)*(chi_v(i,j)+1))*Mr*Mr)/(pi*pi*W*W);
    k(i,j)=i*0.1*1000; %Wave nunber
    lambda(i,j)=2*pi/(k(i,j)); %wave length
    
    omega(i,j)=((1-((R(i,j)*k(i,j))^2)))*(((k(i,j)^2)*R(i,j)*beta*sigma)/16*eta_a); %Without magnetic force
    omegaM(i,j)=((1-((R(i,j)*k(i,j))^2)-((Me*R(i,j)^3)/sigma)))*(((k(i,j)^2)*R(i,j)*beta*sigma)/16*eta_a); %With Magnetic force
   
    omegaMChi(i,j)=((1-((RFix*k(i,j))^2)-((Me_v(i,j)*RFix^3)/sigma)))*(((k(i,j)^2)*RFix*beta*sigma)/16*eta_a);
  
    end
end


% Create color matrix based on Y values
C = zeros(size(omegaM,1), size(omegaM,2), 3); % Initialize RGB color matrix

% Assign red color for Y > 0 and green color for Y < 0
C(:,:,1) = omegaM > 0; % Red channel
C(:,:,2) = omegaM < 0; % Green channel
figure(1)
% Plot the surface
surf(k, R, omegaM,C,'EdgeColor', 'k', 'LineWidth', 0.1);

grid on;

% Adjust view
xlabel('k=2\pi/\lambda [1/m]'); ylabel('R_{min} [\mum]'); zlabel('\tau [1/s]');
title('APG1141-Glycerol system for \chi= 0.36 and variable R_{min} ');
view(3); % 3D view
grid on;


% Create color matrix based on Y values
C = zeros(size(omegaMChi,1), size(omegaMChi,2), 3); % Initialize RGB color matrix
% 
% Assign red color for Y > 0 and green color for Y < 0
C(:,:,1) = omegaMChi > 0; % Red channel
C(:,:,2) = omegaMChi < 0; % Green channel

figure(2)
% Plot the surface
surf(k, chi_v, omegaMChi, C,'EdgeColor', 'k', 'LineWidth', 0.1);

xlabel('k=2\pi/\lambda [1/m]'); ylabel('\chi'); zlabel('\tau [1/s]');
title('APG1141-Glycerol system for R_{min}= 74\mum and variable \chi');
view(3); % 3D view
grid on;