%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function:    main()                                                     %
% Description: Main script file for simulating 1-D ED model               %
%                                                                         %
% Input:       - NIL                                                      %
%                                                                         %
% Output:      - NIL                                                      %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function main()

    % Get Params structure and unpack
    params = getParams();

    
    numCells      = params.numCells;
    densWater     = params.densWater     ;     % Density of Water (kg/m3)
    equivDiaConc  = params.equivDiaConc  ;     % Equivalent diameter of concentrate channel (m)
    equivDiaDil   = params.equivDiaDil   ;     % Equivalent diameter of dilute      channel (m)
    resistBlank   = params.resistBlank   ;
    molWtNitrogen = params.molWtNitrogen ;

    % Data from 0-D optimization case
    memLength    = params.memLength   ; 
    memWidth     = params.memWidth    ; 
    voltCellPair = params.voltCellPair;
    voltTotal    = params.voltTotal   ; 
    curr         = params.curr        ;
    currDens     = params.currDens    ;
    feedSplit    = params.feedSplit   ;

   
    flowConcIn   = params.flowConcIn  ;
    flowDilIn    = params.flowDilIn   ;
    concConcIn   = params.concIn      ; 
    concDilIn    = params.concIn      ; 

    % molConcIn    = flowConcIn*concConcIn ;
    % molDilIn     = flowDilIn*concDilIn   ;
    

    % Initial guess for current density
    iInitGuess   = currDens;
    % independent variable 
    zspan    = linspace(0,memLength,300);
    % Guess for initial condition of state variables
    % initCond = [concConcIn; concDilIn; flowConcIn; flowDilIn; molConcIn; molDilIn; iInitGuess; 0; concConcIn; concConcIn; concDilIn; concDilIn];
    % initCond = [3000; concConcIn; flowConcIn; flowDilIn; molConcIn; molDilIn; iInitGuess; 0; 3000; 3000; concDilIn; concDilIn];
    [initCond, fixFlags] = getInitialConditions();

    % Guess for initial condition of differential variables
    D0       = zeros(12,1);    
    % odeset
    opt      = odeset('InitialSlope', D0,'RelTol',1e-6,'AbsTol',1e-8);

    %select mode (1 specs Vcp as input, 2 is I as input, 3 is Vtot as input)
    for mode = 2
        
        if mode == 1

               % Specifying cell-pair voltage 
               voltCellPair     = voltCellPair; 
               
               % calling getModelEqsRHS function
               fun              = @(z, stateVar, diffVar) getModelEqsRHS(z, stateVar, diffVar, voltCellPair);
               % if feedSplit == 0
               %     yGuess  = initCond;   % your vector of 12 guesses
               %     ypGuess = zeros(12,1);
               %     extraVar = 0;
               %     [initCond, D0, xVar] = computeInitialConditions(yGuess, ypGuess, extraVar);
               %     % initCond(3) = 0;
               % end
               % calling decic function for computing consistent initial conditions
               % [W0_new, D0_new]           = decic(fun,0,initCond, [1;1;1;1;1;1;0;1;0;0;0;0],D0, [0;0;0;0;0;0;0;0;0;0;0;0], opt);
               % [W0_new, D0_new, resNorm] = decic(fun, 0, initCond, [0;1;1;1;1;1;0;1;0;0;0;0], D0, [0;0;0;0;0;0;0;0;0;0;0;0], opt);              
               [W0_new, D0_new] = decic(fun, 0, initCond, fixFlags, D0, zeros(12,1), opt);
               % updating the initial slope with new value
               opt              = odeset(opt,'InitialSlope', D0_new,'RelTol',1e-6,'AbsTol',1e-8);
               % solving the 1-D model with ode15i
               [z, stateVars]   = ode15i(fun, zspan, W0_new, D0_new, opt);

        elseif mode == 2

               % Residual function to equalize current calculated with desired
               res                        = @(voltCellPairCal) getResiduals(voltCellPairCal, mode);
               % Guess of the cell pair voltage value
               voltCellPairGuess          = voltCellPair; 
               convergOptions             = optimset('TolX',1e-6,'TolFun', 1e-8);
               % Using fminsearch to find the actual value of cell pair voltage that matches the target current
               [voltCellPairCal, fVal]    = fminsearch(res, voltCellPairGuess, convergOptions);
               % [voltCellPairCal, fVal]    = fsolve(res, voltCellPairGuess, convergOptions);
               % calling getModelEqsRHS function
               fun                        = @(z, stateVar, diffVar) getModelEqsRHS(z, stateVar, diffVar, voltCellPairCal);
               % calling decic function for computing consistent initial conditions
               % [W0_new, D0_new]           = decic(fun,0,initCond, [1;1;1;1;1;1;0;1;0;0;0;0],D0, [0;0;0;0;0;0;0;0;0;0;0;0], opt);
               % [W0_new, D0_new]           = decic(fun,0,initCond, [0;1;1;1;1;1;0;1;0;0;0;0],D0, [0;0;0;0;0;0;0;0;0;0;0;0], opt);
               [W0_new, D0_new] = decic(fun, 0, initCond, fixFlags, D0, zeros(12,1), opt);
               % event function to check if current density exceeds limiting value
               % eventFcn                   = @(z,y,yp) limCurrDensCrossOver(z, y, yp);
               % updating the initial slope with new value
               opt                        = odeset(opt,'InitialSlope', D0_new,'RelTol',1e-6,'AbsTol',1e-8);%,'Events', eventFcn);
               % solving the 1-D model with ode15i
               % [z, stateVars, te, ye, ie] = ode15i(fun,zspan,W0_new,D0_new,opt);
               [z, stateVars] = ode15i(fun,zspan,W0_new,D0_new,opt);


        elseif mode == 3

               % Residual function to equalize total voltage calculated with desired
               res                     = @(voltCellPairCal) getResiduals(voltCellPairCal, mode);
               % Guess of the cell pair voltage value
               voltCellPairGuess       = voltCellPair;
               convergOptions          = optimset('TolX',1e-6,'TolFun', 1e-6);
               % Using fminsearch to find the actual value of cell pair voltage that matches the target total voltage
               [voltCellPairCal, fVal] = fminsearch(res,voltCellPairGuess, convergOptions);
               % calling getModelEqsRHS function
               fun                     = @(z, stateVar, diffVar) getModelEqsRHS(z, stateVar, diffVar, voltCellPairCal);
               % calling decic function for computing consistent initial conditions
               % [W0_new, D0_new]        = decic(fun, 0, initCond, [0;1;1;1;1;1;0;1;0;0;0;0], D0, [0;0;0;0;0;0;0;0;0;0;0;0], opt);
               [W0_new, D0_new] = decic(fun, 0, initCond, fixFlags, D0, zeros(12,1), opt);
               % event function to check if current density exceeds limiting value
               eventFcn                = @(z,y,yp) limCurrDensCrossOver(z, y, yp);
               % updating the initial slope with new value
               opt                     = odeset(opt,'InitialSlope', D0_new,'RelTol',1e-6,'AbsTol',1e-8,'Events', eventFcn);
               % solving the 1-D model with ode15i
               [z, stateVars]          = ode15i(fun,zspan,W0_new,D0_new,opt);

        end


        % Final profiles after integration
        concConcProfile = real(stateVars(:,1) * molWtNitrogen);     
        concDilProfile  = real(stateVars(:,2) * molWtNitrogen);      
        flowConcProfile = real(stateVars(:,3) .* numCells * 24 * 1000); 
        flowDilProfile  = real(stateVars(:,4) .* numCells * 24 * 1000); 
        currDensProfile = real(stateVars(:,7));                   
        currProfile     = real(stateVars(:,8));
        
        % % Find average flow velocity and Reynolds numbers
        % [uConc, uDil, ReConc, ReDil, ~, ~, ~, ~, ~, ~] = getDimLessNumbers(mean(flowConcProfile/(numCells*24*1000)), mean(flowDilProfile/(numCells*24*1000)));
        % 
        % % Friction factors from Reynolds numbers
        % fConc = 1400/ReConc;
        % fDil  = 104.5/ReDil^0.37;
        % 
        % % Pressure drop 
        % presDropConc = 0.5*fConc*densWater*uConc^2*memLength/equivDiaConc;   % unit is Pa
        % presDropDil  = 0.5*fDil *densWater*uDil ^2*memLength/equivDiaDil ;   % unit is Pa
        % 
        % % get the calculated cell-pair voltage
        % if mode == 1
        %     voltCP = voltCellPair;
        % elseif mode == 2 || mode == 3
        %        voltCP = voltCellPairCal;
        % end
        % 
        % % compute the total voltage
        % voltTot = voltCP*numCells + resistBlank*currEnd/(memLength*memWidth);
        % 
        % % compute power in kW (= watts from electricity needed + pumping the fluid)
        % power = (voltTot*currEnd + (presDropConc*uConc + presDropDil*uDil)/((60*60)^3))/1000; 
        % 
        % Array = [z'; concConcProfile'; concDilProfile'; flowConcProfile'; flowDilProfile'; currDensProfile'; currProfile'];
    end
% % Add a breakpoint at this end to access the computed profiles
% plotting code
plot(z, concConcProfile/10^4, 'LineWidth',2)
% plot(z, concDilProfile/10^4, 'LineWidth',2)
% plot(z, flowConcProfile, 'LineWidth',2)
% plot(z, flowDilProfile, 'LineWidth',2)
% plot(z, currDensProfile, 'LineWidth',2)
xlabel('Membrane Length (m)', FontSize=15)
ylabel('Concentrate Concentration (wt% N)', FontSize=15)
% ylabel('Dilute Concentration (wt% N)', FontSize=14)
% ylabel('Concentrate Flowrate (L/day)', FontSize=14)
% ylabel('Dilute Flowrate (L/day)', FontSize=14)
% ylabel('Current Density (A/m^2)', FontSize=14)
set(gca, 'FontSize', 15)
grid("on")


figure

% Top subplot: concentrate
subplot(2,1,1)
plot(z, concConcProfile/10^4, 'LineWidth', 2)
xlabel('Membrane Length (m)', 'FontSize', 16)
ylabel('C_C (wt% N)', 'FontSize', 16)
set(gca, 'FontSize', 16)
grid on

% Bottom subplot: dilute
subplot(2,1,2)
plot(z, concDilProfile/10^4, 'LineWidth', 2)
xlabel('Membrane Length (m)', 'FontSize', 16)
ylabel('C_D (wt% N)', 'FontSize', 16)
set(gca, 'FontSize', 16)
grid on

% set(gcf,'PaperPositionMode','auto')
% print(gcf,'-depsc2','-painters','-loose','33wtN.eps')
end     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 