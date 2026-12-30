%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function:    getDimLessNumbers(...)                                     %
%                                                                         %  
% Description: Compute DimensionLess numbers in the Electrodialysis cell  %
%                                                                         %
% Input:       flowConc - State Variable: Flowrate in concentrate channel % 
%              flowDil  - State Variable: Flowrate in concentrate channel %
%                                                                         %
% Output:      ReConc    - Reynolds Number in concentrate channel         %
%              ReDil     - Reynolds Number in dilute      channel         %
%              ScConc    - Schmidt Number  in concentrate channel         %
%              ScDil     - Schmidt Number  in dilute      channel         %
%              ShConcCEM - Sherwood Number in concentrate, CEM interface  %
%              ShConcAEM - Sherwood Number in concentrate, AEM interface  %
%              ShDilCEM  - Sherwood Number in dilute     , CEM interface  %
%              ShDilAEM  - Sherwood Number in dilute     , AEM interface  %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [uConc, uDil, ReConc, ReDil, ScConc, ScDil, ShConcCEM, ShConcAEM, ShDilCEM, ShDilAEM] = getDimLessNumbers(flowConc, flowDil, concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens)

    % Get Params structure from the getParams function
    params        = getParams();

    % Unpack parameters
    densWater     = params.densWater     ;     % Density of Water (kg/m3)
    visWater      = params.visWater      ;     % Viscosity of Water (Pa-s)
    memLength     = params.memLength     ; 
    memWidth      = params.memWidth      ;     % Membrane Width  (m)
    diffConc      = params.diffConc      ;     % Diffusivity coefficient of ions in concentrate channel (m2/s)
    diffDil       = params.diffDil       ;     % Diffusivity coefficient of ions in dilute      channel (m2/s) 
    thicknessConc = params.thicknessConc ;     % Thickness of concentrate channel (m)
    thicknessDil  = params.thicknessDil  ;     % Thickness of dilute      channel (m)
    molWtAmmonia  = params.molWtAmmonia  ;

    % Get total salt flux
    [~, ~, ~, saltFluxTotal] = getSaltFluxes(concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens);
    
    % Get total water flux
    [~, ~, ~, waterFluxTotal] = getWaterFluxes(concConcIntCEM, concConcIntAEM, concDilIntCEM, concDilIntAEM, currDens, saltFluxTotal);

    % Flow velocity (m/s); concentrate velocity regularized with transmembrane flux, Eq. (velocity regularization)
    uConc = (flowConc + memLength*memWidth*molWtAmmonia*saltFluxTotal/densWater + memLength*memWidth*waterFluxTotal)/memWidth/thicknessConc/3600;
    uDil  = flowDil/memWidth/thicknessDil/3600;

    ReConc = 2*densWater*uConc*thicknessConc/visWater;
    ReDil  = 2*densWater*uDil *thicknessDil /visWater;

    ScConc = visWater/(densWater*diffConc);
    ScDil  = visWater/(densWater*diffDil );
    
    ShConcCEM = 0.29*(ScConc^0.33*ReConc^0.5);
    ShDilCEM  = 0.29*(ScDil ^0.33*ReDil ^0.5);
    
    % Truncated reference used in Sec. 2.3: raw velocity with ShConcCEM = max(ShConcCEM, 4)
    ShConcAEM = ShConcCEM;
    ShDilAEM  = ShDilCEM;

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 