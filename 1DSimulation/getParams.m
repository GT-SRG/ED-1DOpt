%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function:    getParamas()                                               %
% Description: Function to create a Parameter sctructure                  % 
%              with all parameters                                        %
%                                                                         %
% Input:       -                                                          % 
%                                                                         %
% Output:      params - Structre                                          %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [params] = getParams()

    % Parameters from the 0-D optimization study (primary input to the simulation)
    
    % 3.5 wt% N data
    % params.memWidth      = 0.024368096          ;      % Membrane Width  (m) 
    % params.memLength     = 3.832782646          ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0                    ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.755873795          ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 377.9459017          ;      % Total voltage specification (V)
    % params.currDens      = 360.1765155          ;      % Current Density (A/m2)
    % params.curr          = 33.63962743          ;      % Current (A)

    % 2.5 wt% N data
    % params.memWidth      = 0.06051694067046102  ;      % Membrane Width  (m) 
    % params.memLength     = 3.4936003146453705   ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0.008037367123724427 ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.40979764448329953  ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 204.8996616983972    ;      % Total voltage specification (V)
    % params.currDens      = 158.82107551168198   ;      % Current Density (A/m2)
    % params.curr          = 33.57826989816379    ;      % Current (A)
    % 
    % 3.3 wt% N data
    params.memWidth      = 0.03354007187147791   ;      % Membrane Width  (m) 
    params.memLength     = 3.818851391612411      ;      % Membrane Length (m) 
    params.thicknessConc = 0.001                  ;      % Thickness of concentrate channel (m)
    params.thicknessDil  = 0.001                  ;      % Thickness of dilute      channel (m)  
    params.feedSplit     = 0                      ;      % Feed split deciding flow to both channels
    params.voltCellPair  = 0.5925382505177997     ;      % Cell-Pair voltage specification (V)
    params.voltTotal     = 296.269968780121     ;      % Total voltage specification (V)
    params.currDens      = 263.42637587251477      ;      % Current Density (A/m2)
    params.curr          = 33.74084884895079      ;      % Current (A)

    % Paper1's 2.9 wt% N data
    % params.memWidth      = 0.060191520502864346   ;      % Membrane Width  (m) 
    % params.memLength     = 3.5155755734645275     ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                  ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                  ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0.0007458635487785699  ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.41742062836525307    ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 208.7111621292853      ;      % Total voltage specification (V)
    % params.currDens      = 160.28643587945643     ;      % Current Density (A/m2)
    % params.curr          = 33.917866351053334     ;      % Current (A)
    
    % Paper1's 3.3 wt% N data
    % params.memWidth      = 0.03354148243919475    ;      % Membrane Width  (m) 
    % params.memLength     = 3.8187548392103356     ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                  ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                  ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 10^-5                      ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.592531977677207      ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 296.2668323601821      ;      % Total voltage specification (V)
    % params.currDens      = 263.4220693479856      ;      % Current Density (A/m2)
    % params.curr          = 33.74086314293782      ;      % Current (A)

    % paper1's 0.2 wt% N data
    % params.memWidth      = 0.036178374551991854      ;      % Membrane Width  (m) 
    % params.memLength     = 2.7544621898894666        ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                     ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                     ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 00.5946471050282403       ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.3453904842190711        ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 172.6955797361645         ;      % Total voltage specification (V)
    % params.currDens      = 135.5223169552519         ;      % Current Density (A/m2)
    % params.curr          = 13.505065158177969        ;      % Current (A)
    
    % paper1's 1 wt% N data
    % params.memWidth      = 0.05895984580006412      ;      % Membrane Width  (m) 
    % params.memLength     = 3.4636473893129254        ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                     ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                     ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0.07686738631168476       ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.3735915496663834        ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 186.7965482015567         ;      % Total voltage specification (V)
    % params.currDens      = 151.4803787731994         ;      % Current Density (A/m2)
    % params.curr          = 30.934734600194265        ;
    
    % paper1's 2 wt% N data
    % params.memWidth      = 0.06063615069863246      ;      % Membrane Width  (m) 
    % params.memLength     = 3.474013996490751        ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                     ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                     ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0.020322985406781794       ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.39951527634286        ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 199.7584644515302         ;      % Total voltage specification (V)
    % params.currDens      = 156.90041682747497         ;      % Current Density (A/m2)
    % params.curr          = 33.051204008032464        ;      % Current (A)
    
    % paper1's 2.9 wt% N data
    % params.memWidth      = 0.060191520502864346      ;      % Membrane Width  (m) 
    % params.memLength     = 3.5155755734645275        ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                     ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                     ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0.0007458635487785699       ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.41742062836525307        ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 208.7111621292853         ;      % Total voltage specification (V)
    % params.currDens      = 160.28643587945643         ;      % Current Density (A/m2)
    % params.curr          = 33.917866351053334        ;      % Current (A)
    
    % paper1's 3.3 wt% N data
    % params.memWidth      = 0.03354148243919475      ;      % Membrane Width  (m) 
    % params.memLength     = 3.8187548392103356        ;      % Membrane Length (m) 
    % params.thicknessConc = 0.001                     ;      % Thickness of concentrate channel (m)
    % params.thicknessDil  = 0.001                     ;      % Thickness of dilute      channel (m)  
    % params.feedSplit     = 0                  ;      % Feed split deciding flow to both channels
    % params.voltCellPair  = 0.592531977677207        ;      % Cell-Pair voltage specification (V)
    % params.voltTotal     = 296.2668323601821         ;      % Total voltage specification (V)
    % params.currDens      = 263.4220693479856         ;      % Current Density (A/m2)
    % params.curr          = 33.74086314293782        ;      % Current (A)

    % Constants
    params.F             = 96485      ;     % Fardays constant (C/mol)
    params.RinJoule      = 8.314      ;     % Gas Constant     (J/mol K)
    params.RinBar        = 8.314*10^-5;     % Gas Constant     (m3 bar/mol K)
    params.vantHoffCoeff = 2          ;     % Van Hoff't coefficient (2 for NH4Cl)

    % Membrane Properties
    params.transCEM      = 0.95       ;      % Transport number of counter ion in CEM 
    params.transAEM      = 0.95       ;      % Transport number of counter ion in AEM 
    params.diffCEM       = 1E-12      ;      % Diffusivity coefficient of ions in CEM (m2/s) 
    params.diffAEM       = 1E-12      ;      % Diffusivity coefficient of ions in AEM (m2/s) 
    params.thicknessCEM  = 0.00011    ;      % Thickness of CEM (m)
    params.thicknessAEM  = 0.000105   ;      % Thickness of AEM (m)
    params.waterPermCEM  = 7.776E-6   ;      % Water permeability constant in CEM (m3/bar h2 m2) 
    params.waterPermAEM  = 6.30E-6    ;      % Water permeability constant in AEM (m3/bar h2 m2)
    params.permSelCEM    = 0.9        ;      % Permselectivity of CEM (m)
    params.permSelAEM    = 0.9        ;      % Permselectivity of AEM (m) 
    params.resistCEM     = 2.5*10^-4  ;      % Resistance of CEM (ohm m2)
    params.resistAEM     = 1.8*10^-4  ;      % Resistance of CEM (ohm m2)
    params.resistBlank   = 2*10^-5    ;      % Blank or open-circuit resistance (ohm m2)

    % Channel Properties
    params.transNH4      = 0.491                  ;  % Transport number of NH4+ in fluid channel 
    params.transCl       = 0.509                  ;  % Transport number of Cl-  in fluid channel 
    params.waterTrans    = 6 + 8                  ;  % Water transport number (NH4+ = 6, Cl- = 8)  
    params.diffConc      = 1.84E-9                ;  % Diffusivity coefficient of ions in concentrate channel (m2/s)
    params.diffDil       = 1.84E-9                ;  % Diffusivity coefficient of ions in dilute      channel (m2/s)
    params.equivDiaConc  = 2*params.thicknessConc ;  % Equivalent diameter of concentrate channel (m)
    params.equivDiaDil   = 2*params.thicknessDil  ;  % Equivalent diameter of dilute      channel (m)
    params.conducConc    = 149.6*10^-4            ;  % Equivalent conductivity of Concentrate Stream (S m2/mol)
    params.conducDil     = 149.6*10^-4            ;  % Equivalent conductivity of Dilute      Stream (S m2/mol)


    % Process Conditions and general fluid properties
    params.temp          = 273.15+25      ;      % Temperature (K)
    params.molWtNitrogen = 14.0067        ;      % Molecular weight of Nitrogen (g/mol)
    params.molWtAmmoniaG = 53.491         ;      % Molecular weight of Ammonia (g/mol)
    params.molWtAmmonia  = 53.491*10^-3   ;      % Molecular weight of Ammonia (kg/mol)
    params.molWtWater    = 0.018          ;      % Molecular weight of Water (kg/mol)
    params.densWater     = 1000           ;      % Density of Water (kg/m3)
    params.visWater      = 1E-3           ;      % Viscosity of Water (Pa-s)
    params.numCells      = 500            ;      % Number of cell pairs in a single-ED unit
    params.flowIn        = 192555/1000/24 ;      % Inlet flowrate to the ED unit (m3/hr)
    params.concIn        = 1366/14.0067   ;      % Inlet concentration to the ED unit (mol/m3)

    % Inlet flowrates to concentrate and dilute channels based on feedSplit
    % if params.feedSplit < 10^-5
    %     params.feedSplit = 10^-5;
    % end
    params.flowConcIn    = params.flowIn*params.feedSplit      /params.numCells ; 
    params.flowDilIn     = params.flowIn*(1 - params.feedSplit)/params.numCells ; 

    % Constants for Osmotic coefficient correlation  
    params.beta0       = 0.0522    ;
    params.beta1       = 0.1918    ;
    params.CPhi        = -0.003    ;

    % Constants for Acitivity coefficient correlation    
    params.alpha       = 2         ;   
    params.bPrime      = 1.2       ;
    params.DebHuck     = 0.3915    ;  % Debye-Huckel Constant
   
    % Constants for Equivalent Conductivity correlation  
    params.ionicRadius    = 4.35*1e-8    ; % Ionic radius of NH4Cl in cm
    params.dielecConst    = 78.4         ; % Dielectric Constant     
    params.conducInfDil   = 149.6        ; % Equivalent conductivity at infinite dilution (Scm^2/mol)

    % Booleans to turn on/off the correlations (1 for on, 0 for off)
    params.toggleOsm      = 1  ; % Boolean to turn off the osmotic coefficient correlations
    params.toggleAct      = 1  ; % Boolean to turn off the activity coefficient correlations
    params.toggleEqCond   = 1  ; % Boolean to turn off the equivalent conductivity correlations
    params.toggleIntConc  = 1  ; % Boolean to turn off the interfacial concentration computations (Concentration Polarization)



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%