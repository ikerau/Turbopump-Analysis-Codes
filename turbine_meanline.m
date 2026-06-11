clc;
clear all
close all
clearvars;
addpath("C:\Program Files\Cantera\matlab\toolbox")
%% Isentropic Flow Functions

function a_crit = a_crit(R, T0,gamma)
    gp1 = gamma + 1;
    g_gp1 = gamma./gp1;
    a_crit = sqrt(2.*g_gp1.*R.*T0);
end

function Mach = lambda_to_mach(lam, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    dva_gp1 = 2./gp1;
    gm1_gp1 = gm1./gp1;
    Mach = sqrt(dva_gp1.*(lam^2)./(1 - gm1_gp1.*lam^2));
end

function lambda = mach_to_lambda(Mach, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    gp1_2 = gp1./2;
    gm1_2 = gm1./2;
    lambda = sqrt((gp1_2.*Mach^2)./(gm1_2.*Mach^2 + 1));
end

function p_P0 = isentropic_p_P0(lambda, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    gm1_gp1 = gm1./gp1;
    g_gm1 = gamma./gm1;
    p_P0 = (1 - gm1_gp1.*lambda^2)^g_gm1;
end

function lambda = lambda_from_p_P0(p_P0, gamma)
   fun = @(lam)  isentropic_p_P0(lam, gamma) - p_P0;
   lambda = fsolve(fun, 0.5);
end

function t_T0 = isentropic_t_T0(lambda, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    gm1_gp1 = gm1./gp1;
    t_T0 = (1 - gm1_gp1.*lambda^2);
end

function P02_P01 = total_press_loss(lam, phi, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    gm1_gp1 = gm1./gp1;
    g_gm1 = gamma./gm1;
    term1 = (1 - gm1_gp1 .* (lam ./ phi)^2) ./ (1 - gm1_gp1 .* lam^2);
    P02_P01 = term1^g_gm1;
end

function [T0w, P0w] = relative_from_total_T0_P0(T0, P0, gamma, R, W, C)

    % Relative total temperature from energy difference between frames
    T0w = T0 + ((gamma - 1) ./ (2 .* gamma .* R)) .* (W.^2 - C.^2);

    % Lambda values in absolute and relative frames (via provided function)
    lam_c = C ./ a_crit(R, T0, gamma);
    lam_w = W ./ a_crit(R, T0w, gamma);

    % Relative total pressure using isentropic p./p0 (as function of lambda)
    P0w = P0 .* ( isentropic_p_P0(lam_c, gamma) ./ isentropic_p_P0(lam_w, gamma) );
end

%% Flow Area Functions

function mdot = compressible_flowrate(Area, P0, T0, R, Mach, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    gm1_2 = gm1./2;
    gp1_2gm1 = gp1./(2.*(gm1));
    mdot = (Area.*P0./sqrt(T0)) .* sqrt(gamma./R) .* Mach .* (1 + gm1_2.*Mach^2)^(-gp1_2gm1);
end

function vel = velocity_from_flowrate(mdot, Area, P0, T0, R, gamma, supersonic)
    %Check if Flow is Supersonic
    if supersonic
        M_guess = 2;
    else
        M_guess = 0.5;
    end
    %Converge on Mach Number
    fun = @(Mach) compressible_flowrate(Area, P0, T0, R, Mach, gamma) - mdot;
    M = fsolve(fun, M_guess);
    lambda = mach_to_lambda(M, gamma);
    vel = lambda .* a_crit(R, T0, gamma);
end

function P0 = P0_from_mdot(Area, T0, R, Mach, mdot, gamma)
    gp1 = gamma + 1;
    gm1 = gamma - 1;
    gm1_2 = gm1./2;
    expn = gp1./(2.*gm1);

    denom = Area .* sqrt(gamma./(R.*T0)) .* Mach .* (1 + gm1_2.*Mach^2)^(-expn);

    P0 = mdot ./ denom;   % Pa
end

%% Gas Functions

function [gamma, R] = thermo_update(T, P, gas)

    set(gas, 'T', T, 'P', P);

    % Mass-based heat capacities
    cp = cp_mass(gas);   % J./kg-K
    cv = cv_mass(gas);   % J./kg-K

    % Ratio of specific heats
    gamma = cp ./ cv;

    % Mixture-specific gas constant
    R = gasconstant ./ meanMolecularWeight(gas);  % J./kg-K
end

%% Turbine Functions
function phi_inc = incidence_loss(LE_t, s, alpha_1, alpha_2, incidence, profile_phi)

    % Convert incidence to degrees
    incidence_deg = incidence .* 180./pi;

    % Base X' parameter
    X_prime = (LE_t./s)^(-1.6) .* ...
              (cos(alpha_1)./cos(alpha_2))^(-2) .* ...
              incidence_deg;

    % Base profile loss
    dp_des = 1 - profile_phi^2;

    % Piecewise coefficients
    if (X_prime > 0 && X_prime < 800)
        a = 0.778e-5;
        b = 0.56e-7;
        c = 0.4e-10;
        d = 2.054e-19;
        dp = a.*X_prime + b.*X_prime^2 + c.*X_prime^3 + d.*X_prime^6;

    elseif (X_prime < 0 && X_prime > -800)
        a = -5.1734e-6;
        b = 7.6902e-9;
        dp = a.*X_prime + b.*X_prime^2;
        
    elseif (X_prime < -800)
        dp = 0.01;
        phi_inc = sqrt(1 - (dp_des + dp));
        return;
        
    else % X_prime > 800
        dp = 0.1;
        phi_inc = sqrt(1 - (dp_des + dp));
        return;
    end

    % Final incidence loss factor
    phi_inc = sqrt(1 - (dp_des + dp));
end
%% Operational Inputs %%

% Operating Conditions
n = 10;
RPM = linspace(20000,40000,n); %Revolutions per Minute
N = RPM.*2.*pi./60; %rad./s
P_exit = 14.7 .* 6894.76;      % Pa (back pressure)
mass_flowrates = linspace(0.10, 0.20, n);
P01 = 230 .* 6894.76;        % Pa (upstream total), THIS IS A GUESS

gg = true;
gas = Solution('gri30.yaml');
if gg
    % Working Fluid
    T01 = 1000;                         % K 
   
    % Species mole fractions (unordered input works fine)
    x = [ ...
        'CH4:0.09567, ' ...
        'CO:0.43448, ' ...
        'CO2:0.18688, ' ...
        'C2H6:0.00001, ' ...
        'H2:0.05804, ' ...
        'H2O:0.14386, ' ...
        'C:0.08105'];
else
    T01 = 300;
    x = ['N2:1.00'];
end


% Set the state with composition
set(gas, 'T', T01, 'P', P01, 'X', x);
 [gamma, R_gas] = thermo_update(T01, P01, gas);

% Nozzle
Cd_nozz = 0.93;
phi = 0.975;
num_nozzle = 1; % Number of Nozzles
R_throat = 0.5 .*0.325 .* 0.0254; % (in), Meters, Nozzle Throat Radius
A_throat = num_nozzle.*Cd_nozz.*pi.*R_throat^2; %sq.Meters, Throat Area
R_exit = 0.5.*0.475.* 0.0254; % (in), Meters, Nozzle Exit Radius
A_exit = num_nozzle.*pi.*R_exit^2; %sq.Meters, Exit Area
alpha_1 = 74; % Degrees, Setting Angle

% Rotor
num_blades = 55;
D_turb = 4 .* 0.0254; % Meters, Mean Diameter
beta_1 = 65; % Degrees, Inlet Metal Angle
beta_2 = beta_1; % Degrees, Outlet Metal Angle
chord_rotor = 0.5 .* 0.0254;
blade_height = 0.5;
LE_t = 0.005 .* 0.0254; % Leading Edge Thickness
rotor_pitch = pi.*D_turb./num_blades;


for i = 1:length(mass_flowrates)
    mdot = mass_flowrates(i);
    for j = 1:length(RPM)
        U = 0.5 .* D_turb .* N(j); % Meters./second, Tip Speed
        nozzle_throat_converg = false;
    
        while ~nozzle_throat_converg
            %Properties in Throat
            P_star = P01 .*  isentropic_p_P0(1, gamma);
            T_star = T01 .*  isentropic_t_T0(1, gamma);
            [gamma, R_gas] = thermo_update(T_star, P_star, gas);
            P01_new = P0_from_mdot(A_throat, T01, R_gas, 1, mdot, gamma);
            error = abs(P01_new - P01)./P01;
            if error < 1e-6
                nozzle_throat_converg = true;
            end
            P01 = P01_new;
        end
        
        % Expansion Guess
        S1 = entropy_mass(gas);
        C2_ad = velocity_from_flowrate(mdot, A_exit, P01, T01, R_gas, gamma, true);
        C2 = C2_ad .* phi;
        lambda_2 = C2 ./ a_crit(R_gas, T01, gamma);
        P02 =P01.* total_press_loss(lambda_2, phi, gamma);
        T02 = T01;
        
        nozzle_exit_converg = false;
        
        while ~nozzle_exit_converg
            %Properties at Exit
            P2 = P02 .*  isentropic_p_P0(lambda_2, gamma);
            T2 = T02 .*  isentropic_t_T0(lambda_2, gamma);
            [gamma, R_gas] = thermo_update(T2, P2, gas);
        
            C2_ad = velocity_from_flowrate(mdot, A_exit, P01, T01, R_gas, gamma, true);
            C2 = C2_ad .* phi;
            lambda_2 = C2 ./ a_crit(R_gas, T01, gamma);
            P02_new =P01.* total_press_loss(lambda_2, phi, gamma);
            error = abs(P02_new - P02)./P02;
            if error < 1e-6
                nozzle_exit_converg = true;
            end
            P02 = P02_new;
        end
        
        P_exp_low = P2 .* 0.01;
        P_exp_high = P2 .* 10;
        
        back_press_conerg = false;
        while ~back_press_conerg
            %Expansion Guess
            P_guess = (P_exp_high + P_exp_low)./2;
            lambda_2 = lambda_from_p_P0(P_guess./P02, gamma);
            
            %Post-Expansion Velocity Triangle
            C2 = lambda_2 .* a_crit(R_gas, T02, gamma);
            Cm2 = C2 .* cosd(alpha_1);
            Cu2 = C2 .* sind(alpha_1);
            Wu2 = Cu2 - U;
            W2 = sqrt(Wu2^2 + Cm2^2);
            beta_2_flow = acosd(Cm2./W2);
            inc = beta_2_flow - beta_2;
            
            %Enthalpy Turbine Inlet
            set(gas, 'T', T02, 'P', P02, 'X', x);
            h02  = enthalpy_mass(gas);
            h2 = h02 - 0.5.*C2^2;
            h02_rel = h2 + 0.5.*W2^2;
        
            % Relative Total Quanitties
            [T0w2, P0w2] = relative_from_total_T0_P0(T02, P02, gamma, R_gas, W2, C2);
            T0w3 = T0w2;
        
            % Profile Loss
            lambda_w2  = W2 ./ a_crit(R_gas, T0w2, gamma);
            M_w2 = lambda_to_mach(lambda_w2, gamma);
            turning = deg2rad((90 - beta_1) + (90 - beta_2));
            psi = (1 - 0.23 .* (1 - (turning^3)./pi)) .* (1 - 0.05 .* (M_w2 - 1)^2) .* (1 - 0.06 .* (chord_rotor./blade_height));
            psi = incidence_loss(LE_t, rotor_pitch, beta_1, beta_2, inc, psi);
            W3 = psi.*W2 .* (cosd(beta_2)./cosd(beta_1));
            lambda_w3  = W3 ./ a_crit(R_gas, T0w3, gamma);
        
            P0w3 = P0w2.* total_press_loss(lambda_w3, psi, gamma);
            
            % Enforce relative total Enthalpy
            energy_rotor_converg = false;
            while ~energy_rotor_converg
                P3 = P0w3 .*  isentropic_p_P0(lambda_w3, gamma);
                T3 = T0w3 .*  isentropic_t_T0(lambda_w3, gamma);
                [gamma, R_gas] = thermo_update(T3, P3, gas);
                setState_HP(gas, [h02_rel, P0w3]);
                T0w3 = temperature(gas);
                lambda_w3  = W3 ./ a_crit(R_gas, T0w3, gamma);
                P0w3_new = P0w2.* total_press_loss(lambda_w3, psi, gamma);
                
                error = abs(P0w3_new - P0w3)./P0w3;
                if error < 1e-6
                    energy_rotor_converg = true;
                end
                P0w3 = P0w3_new;
            end
            
            % Converge on Turbine Back Pressure
            press_error = abs(P3 - P_exit)./P_exit;
            if press_error < 1e-2
                back_press_conerg = true;
            elseif P3 > P_exit
                P_exp_high = P_guess;
            elseif P3 < P_exit
                P_exp_low = P_guess;
            end
        
        end
        
        %Exit Velocity Triangle
        Wu3 = W3 .* sind(beta_2);
        Cu3 = Wu3 - U;
        Cm3 = W3 .* cosd(beta_2);
        C3 = sqrt(Cm3^2 + Cu3^2);
        
        h3 = h02_rel - 0.5.*W3^2;
        h03 = h3 + 0.5.*C3^2;
        
        %% Turbine Performance
        
        % Full Admission Performance
        dH_full_adm = (h02 - h03);
        
        %Isentropic Work
        setState_SP(gas, [S1, P3]);
        h3_is = enthalpy_mass(gas);
        dH_is = h02 - h3_is;
        
        full_adm_eff = dH_full_adm./dH_is;
        
        %Windage and Partiality
        
        K = C3./C2;
        f = 2.*R_exit.*(cosd(alpha_1) + (sind(alpha_1))./(tand(90 - alpha_1))) .* num_nozzle;
        F = f./(pi.*D_turb);
        rho_imp_turb = P2./(R_gas .* T2) .* 0.0624;
        VR = U./C2;
        partial_adm_eff = ((1 + K.*(1 - (rotor_pitch./(3.*f))))./(1 + K)).*full_adm_eff...
        - (5.6.*10^(-5)).*(VR^2).*rho_imp_turb.*RPM(j).*((1-F)./F);
        
        turbine_power(i,j) = dH_is.* partial_adm_eff .* mdot;
        disp(turbine_power(i,j))
        velocity_ratio(i,j) = VR;
        turbine_efficiency(i,j) = partial_adm_eff;
        pressure_ratio(i,j) = P01/P3;
    end
end

figure; hold on
for j = 1:length(RPM)
    plot(velocity_ratio(:,j), turbine_efficiency(:,j).*100, '-o', ...
         'DisplayName', sprintf('%.0f RPM', RPM(j)));
end
xlabel('U/Co')
ylabel('Efficiency, %')
title('Efficiency vs U/Co (Iso-Speed Lines)')
legend show
legend('Location','bestoutside')
grid on

figure; hold on
for j = 1:length(RPM)
    plot(pressure_ratio(:,j), turbine_power(:,j)./1000, '-o', ...
         'DisplayName', sprintf('%.0f RPM', RPM(j)));
end
xlabel('Pressure Ratio')
ylabel('Power [kW]')
title('Power vs Pressure Ratio')
legend show
legend('Location','bestoutside')
grid on

% Step 1: build grids
[MF, RPM] = meshgrid(mass_flowrates, RPM);

% Step 2: contour plot
figure;
contourf(MF, RPM, turbine_power.'/1000, n, 'LineStyle','none'); % note transpose (Ns x Nf)
a = colorbar;
a.Label.String = 'Power [kW]';
xlabel('Mass Flowrate [kg/s]');
ylabel('Speed [RPM]');
title('Turbine Power Contour');


%Results
% disp("Turbine Power                       = "+turbine_power./1000+" kW")
% disp("Turbine Efficiency                 = "+partial_adm_eff.*100+" %")
% disp("Pressure Ratio                        = "+P01./P3+" --")
% disp("Upstream Total Pressure   = "+P01./6894.76+" psia")
% disp("Velocity Ratio                         = "+VR+" --")
% disp("Relative Inlet Mach               = "+M_w2+" --")





