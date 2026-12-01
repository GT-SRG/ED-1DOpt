#------------------------------------------------------------------------------
# function:     getVars()                                                     #
# Desctiption:  Function to define variables in the optimization problem      #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with variables added as components                        #
#                                                                             #
#------------------------------------------------------------------------------

import pyomo.environ as pyo
import pyomo.dae as pyodae


def getVars(m, x):

    # Defining all the variables in the model    

    m.flowOutDiluteND          = pyo.Var(m.L, initialize = 0.95        , within = pyo.NonNegativeReals, bounds = (0     , 100 ))
    m.moleOutConcentrateND     = pyo.Var(m.L, initialize = 0.75        , within = pyo.NonNegativeReals, bounds = (0     , 100 ))
    m.moleOutDiluteND          = pyo.Var(m.L, initialize = 0.25        , within = pyo.NonNegativeReals, bounds = (0     , 100 ))
    m.concOutDiluteND          = pyo.Var(m.L, initialize = 0.04/0.1366 , within = pyo.NonNegativeReals, bounds = (10**-3, 100 ))

    # undiscretized variables
    if x < 2.375*10**4:
        m.flowSplit                = pyo.Var(initialize = 0.05                 , within = pyo.NonNegativeReals, bounds = (0.002   ,0.6))
        m.currentDensity           = pyo.Var(m.L, initialize = 145             , within = pyo.NonNegativeReals, bounds = (0     , 1000))
        m.flowOutConcentrateND     = pyo.Var(m.L, initialize = 0.05            , within = pyo.NonNegativeReals, bounds = (0     , 100 ))
        m.concOutConcentrateND     = pyo.Var(m.L, initialize = x/1366          , within = pyo.NonNegativeReals, bounds = (1, 100 ))
        m.dmoleOutConcentrateNDdL = pyodae.DerivativeVar(m.moleOutConcentrateND, withrespectto = m.L, initialize = 1  )
        m.dconcOutConcentrateNDdL = pyodae.DerivativeVar(m.concOutConcentrateND, withrespectto = m.L, initialize = 1  )
    else:
        m.flowSplit                = pyo.Var(initialize = 0                    , within = pyo.NonNegativeReals, bounds = (0     , 0.6 ))
        m.currentDensity           = pyo.Var(m.L, initialize = 350             , within = pyo.NonNegativeReals, bounds = (0     , 2500))
        m.flowOutConcentrateND     = pyo.Var(m.L, initialize = 0               , within = pyo.NonNegativeReals, bounds = (0     , 100 ))
        m.concOutConcentrateND     = pyo.Var(m.L, initialize = x/1366          , within = pyo.NonNegativeReals, bounds = (1.05  , 100 ))
        m.dmoleOutConcentrateNDdL = pyodae.DerivativeVar(m.moleOutConcentrateND, withrespectto = m.L, initialize = 1  )
        m.dconcOutConcentrateNDdL = pyodae.DerivativeVar(m.concOutConcentrateND, withrespectto = m.L, initialize = 1  )

    m.memLength                = pyo.Var(initialize = 3.75    , within = pyo.NonNegativeReals, bounds = (0.01 , 100  ))
    m.memWidth                 = pyo.Var(initialize = 0.02 , within = pyo.NonNegativeReals, bounds = (0.01 , 100 ))
    m.thicknessConcentrate     = pyo.Var(initialize = 0.001, within = pyo.NonNegativeReals, bounds = (0.001, 1  ))
    m.thicknessDilute          = pyo.Var(initialize = 0.001, within = pyo.NonNegativeReals, bounds = (0.001, 1  ))
    m.voltCellPair             = pyo.Var(initialize = 0.81    , within = pyo.NonNegativeReals, bounds = (0.01 , 10   ))
    
    # Total current profile along the channel
    m.I_profile               = pyo.Var(m.L, initialize = 34, within = pyo.NonNegativeReals)

    # Differential variables for DAE discretization
    m.dflowOutConcentrateNDdL = pyodae.DerivativeVar(m.flowOutConcentrateND, withrespectto = m.L, initialize =  1  )
    m.dflowOutDiluteNDdL      = pyodae.DerivativeVar(m.flowOutDiluteND     , withrespectto = m.L, initialize = -1  )
    m.dmoleOutDiluteNDdL      = pyodae.DerivativeVar(m.moleOutDiluteND     , withrespectto = m.L, initialize = -1  )
    m.dconcOutDiluteNDdL      = pyodae.DerivativeVar(m.concOutDiluteND     , withrespectto = m.L, initialize = -1  )

    # Derivative of total current profile with respect to length
    m.dIdL                    = pyodae.DerivativeVar(m.I_profile           , withrespectto = m.L, initialize = 0  )

    # Interfacial concentrations
    m.concOutConcentrateNDIntCEM = pyo.Var(m.L, initialize = x/1366,       )
    m.concOutDiluteNDIntCEM      = pyo.Var(m.L, initialize = 0.04/0.1366,  )
    m.concOutConcentrateNDIntAEM = pyo.Var(m.L, initialize = x/1366,       )
    m.concOutDiluteNDIntAEM      = pyo.Var(m.L, initialize = 0.04/0.1366,  )

    # Resistances and Donnan potentials
    m.resConcentrate      = pyo.Var(m.L, initialize = 10**-5, bounds = (10**-8, 1), within = pyo.NonNegativeReals)
    m.resDilute           = pyo.Var(m.L, initialize = 10**-5, bounds = (10**-8, 1), within = pyo.NonNegativeReals)
    m.voltNonOhmicCEM     = pyo.Var(m.L, initialize = 10**-2, bounds = (10**-7, 1), within = pyo.NonNegativeReals)
    m.voltNonOhmicAEM     = pyo.Var(m.L, initialize = 10**-2, bounds = (10**-7, 1), within = pyo.NonNegativeReals)

    # Extra variables for recycle flow and concentration calculations
    m.flowOutRecycleND         = pyo.Var(initialize = 50000/192555, within = pyo.NonNegativeReals, bounds= (0,100))
    m.flowOutTotalConc         = pyo.Var(initialize = 10000, within = pyo.NonNegativeReals, bounds= (0,192555))
    m.concOutTotalConc         = pyo.Var(initialize = 1, within = pyo.NonNegativeReals, bounds= (0,10000))

    # Mixer outlet variables
    m.flowOutMixerND1          = pyo.Var(initialize = 50000/192555, within = pyo.NonNegativeReals, bounds= (0,100)) 
    m.concOutMixerND1          = pyo.Var(initialize = 3/0.1366, within = pyo.NonNegativeReals, bounds= (0,100))