clear all;close all;clc;
warning off
%% To make sure that matlab will find the functions. You must change it to your situation 
relativepath_to_generalfolder='General'; % relative reference to General folder (assumes the folder is in you working folder)
addpath(relativepath_to_generalfolder); 
%% Load Nasadatabase
TdataBase=fullfile('General','NasaThermalDatabase');
load(TdataBase);
%% Nasa polynomials are loaded and globals are set. 
%% values should not be changed. These are used by all Nasa Functions. 
global Runiv Pref
Runiv=8.314472;
Pref=1.01235e5; % Reference pressure, 1 atm!
Tref=298.15;    % Reference Temperature
%% Some convenient units
kJ=1e3;kmol=1e3;dm=0.1;bara=1e5;kPa = 1000;kN=1000;kg=1;s=1;
%% Given conditions. 
%  For the final assignment take the ones from the specific case you are supposed to do.                  
v1=200;Tamb=250;P3overP2=7;Pamb=55*kPa;mfurate=0.68*kg/s;AF=102.78;             % These are the ones from the book
cFuel='CH4';                                                           % Pick Gasoline as the fuel (other choices check Sp.Name)
%% Select species for the case at hand
iSp = myfind({Sp.Name},{cFuel,'O2','CO2','H2O','N2'});                      % Find indexes of these species
SpS=Sp(iSp);                                                                % Subselection of the database in the order according to {'Gasoline','O2','CO2','H2O','N2'}
NSp = length(SpS);
Mi = [SpS.Mass];
%% Air composition
Xair = [0 0.21 0 0 0.79];                                                   % Order is important. Note that these are molefractions
MAir = Xair*Mi';                                                            % Row times Column = inner product 
Yair = Xair.*Mi/MAir;                                                       % Vector. times vector is Matlab's way of making an elementwise multiplication
%% Fuel composition
Yfuel = [1 0 0 0 0];                                                        % Only fuel
%% Range of enthalpies/thermal part of entropy of species
TR = 200:1:3000;NTR=length(TR);
for i=1:NSp                                                                 % Compute properties for all species for temperature range TR 
    hia(:,i) = HNasa(TR,SpS(i));                                            % hia is a NTR by 5 matrix
    sia(:,i) = SNasa(TR,SpS(i));                                            % sia is a NTR by 5 matrix
end
hair_a= Yair*hia';                                                          % Matlab 'inner product': 1x5 times 5xNTR matrix muliplication, 1xNTR resulT -> enthalpy of air for range of T 
sair_a= Yair*sia';                                                          % same but this thermal part of entropy of air for range of T
% whos hia sia hair_a sair_a                                                  % Shows dimensions of arrays on commandline
%% Two methods are presented to 'solve' the conservation equations for the Diffusor
%-------------------------------------------------------------------------
% ----> This part shows the interpolation method
% Bisection is in the next 'cell'
%-------------------------------------------------------------------------
% [1-2] Diffusor :: Example approach using INTERPOLATION
cMethod = 'Interpolation Method';
sPart = 'Diffusor';
T1 = Tamb;
P1 = Pamb;
Rg = Runiv/MAir;
for i=1:NSp
    hi(i)    = HNasa(T1,SpS(i));
end
h1 = Yair*hi';
v2 = 0;
h2 = h1+0.5*v1^2-0.5*v2^2;                                                  % Enhalpy at stage: h2 > h1 due to kinetic energy
T2 = interp1(hair_a,TR,h2);                                                 % Interpolate h2 on h2air_a to approximate T2. Pretty accurate
for i=1:NSp
    hi2(i)    = HNasa(T2,SpS(i));
    si1(i)    = SNasa(T1,SpS(i));
    si2(i)    = SNasa(T2,SpS(i));
end
h2check = Yair*hi2';                                                        % Single value (1x5 times 5x1). Why do I do compute this h2check value? Any ideas?
s1thermal = Yair*si1';
s2thermal = Yair*si2';
lnPr = (s2thermal-s1thermal)/Rg;                                            % ln(P2/P1) = (s2-s1)/Rg , see lecture (s2 are only the temperature integral part of th eentropy)
Pr = exp(lnPr);
P2 = P1*Pr;
S1  = s1thermal - Rg*log(P1/Pref);                                          % Total specific entropy
S2  = s2thermal - Rg*log(P2/Pref);
% Print to screen
fprintf('\n%14s\n',cMethod);
fprintf('Stage  ||%14s        [unit]\n      NR|%9i %9i\n',sPart,1,2);
fprintf('-------------------------------------\n');
fprintf('%8s| %9.2f %9.2f  [K]\n','Temp',T1,T2);
fprintf('%8s| %9.2f %9.2f  [kPa]\n','Press',P1/kPa,P2/kPa);
fprintf('%8s| %9.2f %9.2f  [m/s]\n','v',v1,v2);
fprintf('---  H/S    -------------------------\n');
fprintf('%8s| %9.2f %9.2f  [kJ/kg]\n','h',h1/kJ,h2/kJ);
fprintf('%8s| %9.2f %9.2f  [kJ/kg/K]\n','Total S',S1/kJ,S2/kJ);
T2int = T2;

%% Two methods are presented to 'solve' the conservation equations for the Diffusor
%-------------------------------------------------------------------------
% ----> This part shows the Bisection method
%-------------------------------------------------------------------------
% [1-2] Diffusor :: Example approach using bisection (https://en.wikipedia.org/wiki/Bisection_method)
cMethod = 'Bisection Method';
sPart = 'Diffusor';
T1 = Tamb;
P1 = Pamb;
Rg = Runiv/MAir;
for i=1:NSp
    hi(i)    = HNasa(T1,SpS(i));
end
h1 = Yair*hi';
v2 = 0;
h2 = h1+0.5*v1^2-0.5*v2^2;                                                  % Enhalpy at stage: h2 > h1 due to kinetic energy
TL = T1;
TH = 1000;                                                                  % A guess for the TH (must be too high)
iter = 0;
while abs(TH-TL) > 0.01
    iter = iter+1;
    Ti = (TL+TH)/2;
    for i=1:NSp
        hi2(i)    = HNasa(Ti,SpS(i));
    end
    h2i = Yair*hi2';                                                        % Single value (1x5 times 5x1). Intermediate value
    if h2i > h2
        TH = Ti; % new right boundary
    else
        TL = Ti; % new left boundary
    end
end
T2 = (TH+TL)/2;
T2bis = T2;
for i=1:NSp
    hi2(i)    = HNasa(T2,SpS(i));
    si1(i)    = SNasa(T1,SpS(i));
    si2(i)    = SNasa(T2,SpS(i));
end
s1thermal = Yair*si1';
s2thermal = Yair*si2';
lnPr = (s2thermal-s1thermal)/Rg;                                            % ln(P2/P1) = (s2-s1)/Rg , see lecture (s2 are only the temperature integral)
Pr = exp(lnPr);
P2 = P1*Pr;
S1  = s1thermal - Rg*log(P1/Pref);                                          % Total entropy stage 1
S2  = s2thermal - Rg*log(P2/Pref);                                          % Total entropy stage 2
% Print to screen
fprintf('\n%14s\n',cMethod);
fprintf('Stage  ||%14s        [unit]\n      NR|%9i %9i\n',sPart,1,2);
fprintf('-------------------------------------\n');
fprintf('%8s| %9.2f %9.2f  [K]\n','Temp',T1,T2);
fprintf('%8s| %9.2f %9.2f  [kPa]\n','Press',P1/kPa,P2/kPa);
fprintf('%8s| %9.2f %9.2f  [m/s]\n','v',v1,v2);
fprintf('---  H/S    -------------------------\n');
fprintf('%8s| %9.2f %9.2f  [kJ/kg]\n','h',h1/kJ,h2/kJ);
fprintf('%8s| %9.2f %9.2f  [kJ/kg/K]\n','Total S',S1/kJ,S2/kJ);
%% Difference between two approaches: so close but not identical
fprintf('----------------------------------------------\n%8s| %9.4f %9.4f  [K]\n----------------------------------------------\n','T2-int vs T2-bis',T2int,T2bis);
%% Here starts your part (compressor,combustor,turbine and nozzle). ...
% Make a choice for which type of solution method you want to use.

%% Compressor
v3 = 0;           
P3 = P2 * P3overP2;   

s_mix_air = sia(:,1:NSp) * Yair'; 

S_mix_air = s_mix_air - Rg * log(P3 / Pref);

T3 = interp1(S_mix_air, TR, S2);

h_mix_air = hia(:,1:NSp) * Yair';
h3 = interp1(TR, h_mix_air, T3);

s3thermal = interp1(TR, s_mix_air, T3);
S3 = s3thermal - Rg * log(P3 / Pref);


%% Combustor 
% Assumptions and Stoichometry
P4 = P3; v4 = v3;
m_f = mfurate;            
m_a = AF * m_f;          
m_tot = m_a + m_f;
M_fuel = Mi(1);          
n_O2_per_kmolFuel = 2; 
n_air_stoich_per_kmolFuel = n_O2_per_kmolFuel / Xair(2);
AF_stoich = (n_air_stoich_per_kmolFuel * MAir) / M_fuel; 
lambda = AF / AF_stoich;
	
% molar flows (kmol/s)
n_fuel = m_f / M_fuel;
n_air_actual = lambda * n_air_stoich_per_kmolFuel * n_fuel;  
n_O2_sup = n_air_actual * Xair(2);
n_N2_sup = n_air_actual * Xair(5);
	
% product molar flows (complete combustion)
n_CO2 = n_fuel;
n_H2O = 2 * n_fuel;
n_O2_left = max(0, n_O2_sup - 2*n_fuel);
n_N2 = n_N2_sup; 
	
% convert to product mass flows [kg/s]
m_CO2 = n_CO2 * Mi(3);
m_H2O = n_H2O * Mi(4);
m_O2  = n_O2_left * Mi(2);
m_N2  = n_N2 * Mi(5);
m_prod = [0, m_O2, m_CO2, m_H2O, m_N2];   
Yprod = m_prod / sum(m_prod);              
	
% convert to mole fractions for product
Xprod = (Yprod ./ Mi) ./ sum(Yprod ./ Mi); 
M_prod = Xprod * Mi';  
% New gas constant for the products
R_prod = Runiv / M_prod; 

h_fuel = HNasa(T3, SpS(1)); 
H_in = m_a * h3 + m_f * h_fuel;   
h_product = H_in / m_tot;                        

% Creating enthalpy and entropy table for T4 inerpolation
h_table = zeros(length(TR), NSp);
s_table = zeros(length(TR), NSp);
for i = 1:NSp
    h_table(:, i) = HNasa(TR, SpS(i));  
    s_table(:, i) = SNasa(TR, SpS(i));  
end

% Using mixture enthalpy vs TR for T4 computation:
h_prod_mix = h_table * Yprod';   
T4 = interp1(h_prod_mix, TR, h_product);  

% compute product properties at T4
for i = 1:NSp
    hi4(i) = HNasa(T4, SpS(i));
    si4(i) = SNasa(T4, SpS(i));
end
h4 = Yprod * hi4';
s4thermal = Yprod * si4';
S4 = s4thermal - R_prod * log(P4/Pref); 
fprintf('Products mass fractions = [%5.3f %5.3f %5.3f %5.3f %5.3f]\n', Yprod);

%%  Turbine 

% Assumptions
v5 = v4;
Wc_dot = m_a*(h3 - h2);
Wc_dot_div_mtot = Wc_dot/m_tot;

% To calculate pressure, enthalpy and entropy table created
for i = 1:NSp
    h_table(:, i) = HNasa(TR, SpS(i)); 
    s_table(:, i) = SNasa(TR, SpS(i));
end

h_mix = h_table * Yprod';    
s_mix = s_table * Yprod';     

% Average cp and R for product mixture
for i = 1:NSp
    cp4(i) = CpNasa(T4, SpS(i));
end
cp4_mixture = sum(Yprod .* cp4);
R_prod = Runiv / (Yprod * Mi');   

% Computing the enthalpy and temperature
h5 = h4 - Wc_dot_div_mtot;
T5 = T4 -  Wc_dot_div_mtot / cp4_mixture;

% Computing the pressure and entropy
P_table = Pref * exp((s_mix - S4) / R_prod);
s5thermal = interp1(TR, s_mix, T5);
P5 = interp1(TR,P_table,T5);
S5 = s5thermal - R_prod * log(P5 / Pref);
Wt_dot = m_tot * (h4 - h5);


%% Nozzle
P6 = Pamb;
v5 = v4;     
  

S_nozzle = s_mix - R_prod * log(P6 / Pref);

T6 = interp1(S_nozzle, TR, S5);

h6 = interp1(TR, h_mix, T6);


v6 = sqrt(2 * (h5 - h6));

% Total entropy at nozzle exit 
s6_thermal = interp1(TR, s_mix, T6); 
S6 = s6_thermal - R_prod*log(P6/Pref);



%% Compressor Results:
fprintf('%8s| %9.2f %9.2f  [K]\n','Temp',T2,T3);
fprintf('%8s| %9.2f %9.2f  [kPa]\n','Press',P2/kPa,P3/kPa);
fprintf('%8s| %9.2f %9.2f  [m/s]\n','v',v2,v3);
fprintf('%8s| %9.2f %9.2f  [kJ/kg/K]\n','Total S',S2/kJ,S3/kJ);
%% Combustor and Turbine Results:
fprintf('%8s| %9.2f %9.2f  [K]\n','Temp',T4,T5);
fprintf('%8s| %9.2f %9.2f  [kPa]\n','Press',P4/kPa,P5/kPa);
fprintf('%8s| %9.2f %9.2f  [m/s]\n','v',v4,v5);
fprintf('%8s| %9.2f %9.2f  [kJ/kg/K]\n','Total S',S4/kJ,S5/kJ);
%% Nozzle Results:
fprintf('%8s| %9.2f %9.2f  [K]\n','Temp',T6);
fprintf('%8s| %9.2f  [kPa]\n','Press',P6/kPa);
fprintf('%8s| %9.2f [m/s]\n','v',v6);
fprintf('%8s| %9.2f [kJ/kg/K]\n','Total S',S6/kJ);













