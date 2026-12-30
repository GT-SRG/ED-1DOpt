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
               % calling getModelEqsRHS function
               fun                        = @(z, stateVar, diffVar) getModelEqsRHS(z, stateVar, diffVar, voltCellPairCal);
               % calling decic function for computing consistent initial conditions
               [W0_new, D0_new] = decic(fun, 0, initCond, fixFlags, D0, zeros(12,1), opt);
               % event function to check if current density exceeds limiting value
               % eventFcn                   = @(z,y,yp) limCurrDensCrossOver(z, y, yp);
               % updating the initial slope with new value
               opt                        = odeset(opt,'InitialSlope', D0_new,'RelTol',1e-6,'AbsTol',1e-8);
               % solving the 1-D model with ode15i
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
               [W0_new, D0_new] = decic(fun, 0, initCond, fixFlags, D0, zeros(12,1), opt);
               % event function to check if current density exceeds limiting value
               opt                     = odeset(opt,'InitialSlope', D0_new,'RelTol',1e-6,'AbsTol',1e-8,'Events');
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
        
        % ---- Power and cost (same equations as the 0-D model, Eqs. 48-59) ----
        thicknessConc = params.thicknessConc;  thicknessDil = params.thicknessDil;
        visWater      = params.visWater;
        rE  = 0.08147;  tau = 2.21e8;                    % $/kWh, s
        A   = memLength*memWidth;                        % area per cell pair (m2)

        if mode == 1
            voltCP = voltCellPair;
        else
            voltCP = voltCellPairCal;
        end
        currEnd = stateVars(end,8);                      % A

        % Average flows per cell pair, (in + out)/2, m3/s
        qC = 0.5*(stateVars(1,3) + stateVars(end,3))/3600;
        qD = 0.5*(stateVars(1,4) + stateVars(end,4))/3600;

        uConc = qC/(memWidth*thicknessConc);   uDil = qD/(memWidth*thicknessDil);
        ReConc = 2*densWater*uConc*thicknessConc/visWater;
        ReDil  = 2*densWater*uDil *thicknessDil /visWater;
        if ReConc < 61, fConc = 1400/ReConc; else, fConc = 104.5/ReConc^0.37; end
        if ReDil  < 61, fDil  = 1400/ReDil;  else, fDil  = 104.5/ReDil^0.37;  end

        presDropConc = densWater*fConc*memLength*uConc^2/(4*thicknessConc);   % Pa
        presDropDil  = densWater*fDil *memLength*uDil ^2/(4*thicknessDil);    % Pa

        voltTot   = voltCP*numCells + resistBlank*currEnd/A;
        powerElec = voltTot*currEnd;                                          % W
        powerPump = (presDropConc*qC + presDropDil*qD)*numCells;              % W
        power     = (powerElec + powerPump)/1000;                             % kW

        capex = 6800*A + 200*numCells*A;
        opex  = 2.778e-7*rE*tau*(powerElec + powerPump);
        vCout = stateVars(end,3)*numCells/3600;                               % m3/s
        tonsN = 1e-6*vCout*stateVars(end,1)*tau*molWtNitrogen;
        cost  = (capex + opex)/tonsN;                                         % $/t-N

        fprintf('C_C(L)=%.4f wt%%N  C_D(L)=%.4f wt%%N  I=%.3f A  Vtot=%.2f V  P=%.3f kW  cost=%.2f $/t-N\n', ...
            stateVars(end,1)*molWtNitrogen/1e4, stateVars(end,2)*molWtNitrogen/1e4, currEnd, voltTot, power, cost);

        % ---------------- Arrays to copy into Excel ----------------
        convWt = molWtNitrogen/1e4;                         % mol/m3 -> wt% N
        % Profiles: z (m), C_C (wt% N), C_D (wt% N), v_C (L/day), i (A/m2)
        profileArray = [z(:), real(stateVars(:,1))*convWt, real(stateVars(:,2))*convWt, ...
            real(stateVars(:,3))*numCells*24*1000, real(stateVars(:,7))];

        % Balance checks (per cell pair; relative residuals)
        massRes  = abs(stateVars(end,3) + stateVars(end,4) - (flowConcIn + flowDilIn)) / (flowConcIn + flowDilIn);
        nitroRes = abs(stateVars(end,3)*stateVars(end,1) + stateVars(end,4)*stateVars(end,2) ...
            - (flowConcIn + flowDilIn)*concConcIn) / ((flowConcIn + flowDilIn)*concConcIn);
        % Drift in n = vC along the channel (relative to the outlet molar flow)
        nvcDrift = max(abs(stateVars(:,5) - stateVars(:,3).*stateVars(:,1))) / abs(stateVars(end,5));

        if mode == 1, fValOut = NaN; else, fValOut = fVal; end

        % Summary: S_feed, C_C(0), C_C(L), C_D(L), I(L), Vcp, fVal, Vtot, P(kW), cost, massRes, nitroRes, nvcDrift
        summaryRow = [feedSplit, stateVars(1,1)*convWt, stateVars(end,1)*convWt, stateVars(end,2)*convWt, ...
            currEnd, voltCP, fValOut, voltTot, power, cost, massRes, nitroRes, nvcDrift];

        disp('summaryRow columns: S_feed | C_C(0) | C_C(L) | C_D(L) | I | Vcp | fVal | Vtot | P(kW) | cost | massRes | nitroRes | nvcDrift');
        disp(summaryRow);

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