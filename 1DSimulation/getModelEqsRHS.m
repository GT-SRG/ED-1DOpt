%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function:    ED_MemSim_SS_DAE_RHS(...)                                  %
% Description: RHS function for differential and algebraic equation       %
%                  system from Campione et al. (2019)                     %
%                                                                         %
% Input:       z             - spacial variable to integrate over         %
%                                  channel length (m)                     %
%              stateVar      - 12 dimensional vector                      % 
%              diffVar       - 12 dimensional vector                      %
%              algVar        - 1 algebraic variable: cell-pair voltage    %
%                                                                         %
% Output:      RHS           - function value for integrator solver       %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [RHS] = getModelEqsRHS(z, stateVar, diffVar, algVar)

    % Pre-defining the size of RHS vector
    RHS = zeros(12,1);

    % All state variables
    concConc       = stateVar(1)  ;
    concDil        = stateVar(2)  ;
    flowConc       = stateVar(3)  ;
    flowDil        = stateVar(4)  ;
    molConc        = stateVar(5)  ;
    molDil         = stateVar(6)  ;
    currDens       = stateVar(7)  ;
    curr           = stateVar(8)  ;
    concConcIntCEM = stateVar(9)  ; 
    concConcIntAEM = stateVar(10) ; 
    concDilIntCEM  = stateVar(11) ; 
    concDilIntAEM  = stateVar(12) ;

    % All differential variables
    dconcConc       = diffVar(1)  ;
    dconcDil        = diffVar(2)  ;
    dflowConc       = diffVar(3)  ;
    dflowDil        = diffVar(4)  ;
    dmolConc        = diffVar(5)  ;
    dmolDil         = diffVar(6)  ;
    dcurrDens       = diffVar(7)  ;
    dcurr           = diffVar(8)  ;
    dconcConcIntCEM = diffVar(9)  ; 
    dconcConcIntAEM = diffVar(10) ; 
    dconcDilIntCEM  = diffVar(11) ; 
    dconcDilIntAEM  = diffVar(12) ;

    % All algebraic variables
    voltCellPair      = algVar; 
    
    % Get Params structure and unpack
    params        = getParams()          ;
    memWidth      = params.memWidth      ;     % Membrane Width  (m) 
    memLength     = params.memLength     ; 
    molWtAmmonia  = params.molWtAmmonia  ;
    molWtWater    = params.molWtWater    ;
    densWater     = params.densWater     ;     % Density of Water (kg/m3)

    % Get Interfacial concentrations 
    % iLim = getInterfaceConcs(concConc, concDil, flowConc, flowDil, concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens);

    % Get total salt flux
    [~, ~, ~, saltFluxTotal] = getSaltFluxes(concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens);
    
    % Get total water flux
    [~, ~, ~, waterFluxTotal] = getWaterFluxes(concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens, saltFluxTotal);
    
    % Get total Ohmic resistance and total non-Ohmic Voltage drop
    [resistTotal, nonOhm] = getResistances(concConc, concDil, concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM);
    
    % Total mass balance on concentrate channel
    RHS(1) = dflowConc - memWidth*waterFluxTotal - memWidth*molWtAmmonia*saltFluxTotal/densWater ;

    % Total mass balance on dilute channel
    RHS(2) = dflowDil + memWidth*waterFluxTotal + memWidth*molWtAmmonia*saltFluxTotal/densWater ;

    % Salt balance on concentrate channel
    RHS(3)  = dmolConc - memWidth*saltFluxTotal; %(dconcDil*flowDil - (-memWidth*saltFluxTotal - concDil*dflowDil));

    % Salt balance on concentrate channel
    RHS(4)  = dmolDil + memWidth*saltFluxTotal;
    
    % Algebraic equation to compute cell-pair voltage
    RHS(5)  = voltCellPair - nonOhm - resistTotal*currDens;

    % Computation of total current from current density (i(x))
    RHS(6)  = dcurr - currDens*memWidth;

    % RHS(7)  = concConcIntCEM - concConc*(1 + currDens/iLim(1)) ; 
    % 
    % RHS(8)  = concConcIntAEM - concConc*(1 + currDens/iLim(2)) ; 
    % 
    % RHS(9)  = concDilIntCEM  - concDil *(1 - currDens/iLim(3)) ; 
    % 
    % RHS(10) = concDilIntAEM  - concDil *(1 - currDens/iLim(4)) ;

    toggleIntConc = params.toggleIntConc;
    if toggleIntConc == 1
        iLim    = getInterfaceConcs(concConc, concDil, flowConc, flowDil, concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens);
        RHS(7)  = concConcIntCEM - concConc*(1 + currDens/iLim(1));
        RHS(8)  = concConcIntAEM - concConc*(1 + currDens/iLim(2));
        RHS(9)  = concDilIntCEM  - concDil *(1 - currDens/iLim(3));
        RHS(10) = concDilIntAEM  - concDil *(1 - currDens/iLim(4));
    else
        RHS(7)  = concConcIntCEM - concConc;
        RHS(8)  = concConcIntAEM - concConc;
        RHS(9)  = concDilIntCEM  - concDil;
        RHS(10) = concDilIntAEM  - concDil;
    end

    RHS(11) = dmolConc - dflowConc*concConc - flowConc*dconcConc;

    RHS(12) = dmolDil - dflowDil*concDil - flowDil*dconcDil;
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%