###############################################################################
# function:     getVars()                                                     #
# Desctiption:  Function to define variables in the optimization problem      #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with variables added as components                        #
#                                                                             #
###############################################################################

import pyomo.environ as pyo


def getVars(m):

    # Defining all the variables in the model    
    m.I                        = pyo.Var(initialize = 30     , within = pyo.NonNegativeReals, bounds = (10**-3, 10**5))
    m.flowSplit                = pyo.Var(initialize = 0      , within = pyo.NonNegativeReals, bounds= (0,1)           )
    m.memLength                = pyo.Var(initialize = 0.01      , within = pyo.NonNegativeReals, bounds= (0.01,100)      )
    m.memWidth                 = pyo.Var(initialize = 5      , within = pyo.NonNegativeReals, bounds= (0.01,10000)    )
    m.thicknessConcentrate     = pyo.Var(initialize = 0.001  , within = pyo.NonNegativeReals, bounds= (0.001,1)       )
    m.thicknessDilute          = pyo.Var(initialize = 0.001  , within = pyo.NonNegativeReals, bounds= (0.001,1)       )
    m.flowOutConcentrateND     = pyo.Var(initialize = 1      , within = pyo.NonNegativeReals, bounds= (0,100)         )
    m.flowOutDiluteND          = pyo.Var(initialize = 1      , within = pyo.NonNegativeReals, bounds= (0,100)         )
    m.concOutConcentrateND     = pyo.Var(initialize = 20     , within = pyo.NonNegativeReals, bounds= (0,100)         )
    m.concOutDiluteND          = pyo.Var(initialize = 0.2    , within = pyo.NonNegativeReals, bounds= (0,100)         )
    m.voltCellPair             = pyo.Var(initialize = 0.5    , within = pyo.NonNegativeReals, bounds= (0,10)          )
    m.resConcentrate           = pyo.Var(initialize = 10**-5 , within = pyo.NonNegativeReals, bounds= (10**-8,1)      )
    m.resDilute                = pyo.Var(initialize = 10**-5 , within = pyo.NonNegativeReals, bounds= (10**-8,1)      )
    m.voltNonOhmicCEM          = pyo.Var(initialize = 10**-2 , within = pyo.NonNegativeReals, bounds= (10**-7,1)      )
    m.voltNonOhmicAEM          = pyo.Var(initialize = 10**-2 , within = pyo.NonNegativeReals, bounds= (10**-7,1)      )
    m.concConcIn               = pyo.Var(initialize = 100        , within = pyo.NonNegativeReals, bounds = (0    , 5000 ) )
    m.concConcInPrime          = pyo.Var(initialize = 0          , within = pyo.NonNegativeReals, bounds = (0    , 10**5) )


    # variables for recycle streams
    m.flowOutRecycleND         = pyo.Var(initialize = 0.1, within = pyo.NonNegativeReals, bounds= (0,100))

    # Product outlet variables
    m.flowOutTotalConc         = pyo.Var(initialize = 10000, within = pyo.NonNegativeReals, bounds= (0,192555))
    m.concOutTotalConc         = pyo.Var(initialize = 3.8/0.1366, within = pyo.NonNegativeReals, bounds= (0,10000))

    # mixer variables
    m.flowOutMixerND1          = pyo.Var(initialize = 0.001, within = pyo.NonNegativeReals, bounds= (0,100)) 
    m.concOutMixerND1          = pyo.Var(initialize = 3/0.1366, within = pyo.NonNegativeReals, bounds= (0,100)) 