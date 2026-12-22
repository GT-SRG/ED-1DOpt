%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% function:    getInitialConditions()                                     %
% Description: Initial guesses and fixed flags for decic. C_C(0) is fixed %
%              to C_feed when feed enters the concentrate channel, and    %
%              left free (set by the hidden constraint) when S_feed = 0.  %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [initCond, fixFlags] = getInitialConditions()

params     = getParams();
concIn     = params.concIn;
flowConcIn = params.flowConcIn;
flowDilIn  = params.flowDilIn;
iInitGuess = params.currDens;

molConcIn  = flowConcIn*concIn;
molDilIn   = flowDilIn*concIn;

% States: [C_C; C_D; v_C; v_D; n_C; n_D; i; I; C_C^CEM; C_C^AEM; C_D^CEM; C_D^AEM]
initCond = [concIn; concIn; flowConcIn; flowDilIn; molConcIn; molDilIn; iInitGuess; 0; concIn; concIn; concIn; concIn];
fixFlags = [1; 1; 1; 1; 1; 1; 0; 1; 0; 0; 0; 0];

if params.feedSplit == 0
    initCond([1 9 10]) = 3000;   % guess only
    fixFlags(1)        = 0;      % C_C(0) determined by decic
end

end