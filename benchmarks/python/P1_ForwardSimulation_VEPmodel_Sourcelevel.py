import os
import sys
import time
import errno
import time
import timeit
import warnings
import numpy as np
import numba
from numba import jit
warnings.simplefilter("ignore")

@jit(nopython=False) 
def VEP2Dmodel(params, constants, init_conditions, SC, dt, ts):
    
    nt=ts.shape[0]
    nn=SC.shape[0]
    
    #parameters
    eta=params[0:nn]
    K=params[-1]
    
    # fixed parameters
    tau0, I1, sigma=constants[0], constants[1], constants[2]


    # simulation from initial point
    x = np.zeros((nn, nt))  # fast voltage
    z = np.zeros((nn, nt))  # slow voltage

    # initial conditions
    x_init, z_init=init_conditions[0], init_conditions[1]
    for i in range(0, nn):
          x[i, 0] = x_init
          z[i, 0] = z_init
    

    # integrate ODE
    for t in range(0, nt-1):
        for i in range(0, nn):
            gx = 0;
            for j in range(0, nn):
                    gx = gx + SC[i, j]*(x[j, t] - x[i, t]);
            dx = 1.0 -  np.power(x[i, t], 3) - 2.0*np.power(x[i, t], 2) - z[i, t] + I1;
            dz = (1./tau0)*(4.*(x[i, t] - eta[i]) - z[i, t] - K*gx);
            x[i, t+1] = x[i, t] + dt*dx + np.sqrt(dt) * sigma * np.random.randn() 
            z[i, t+1] = z[i, t] + dt*dz + np.sqrt(dt) * sigma * np.random.randn()  
  
    
    return np.concatenate((x.reshape(-1) , z.reshape(-1) )) 

# initial paramters
cwd = os.getcwd() + '/benchmarks/python'
Res_dir='data_output_files'
weights = np.loadtxt(os.path.join(cwd+"/ExperimentalData/connectivity", "weights.txt"))
weights = weights/np.max(weights)
num_regions = len(weights)
hz_val=-3.5 
pz_val=-2.4
ez_val=-1.6
ez_idx = np.array([6, 34],  dtype=np.int32)
pz_idx = np.array([5, 11, 27],  dtype=np.int32)
weights[np.ix_(np.array([5,11]), ez_idx)] = 4.0
weights[np.ix_(np.array([27]), ez_idx)] = 1.0
SC=weights
T = 14.0
dt=0.1
ts = np.arange(0, T + dt, dt)
nt=ts.shape[0]
nn=SC.shape[0]
tau0=10.
I1=3.1    
sigma=0. # we assume ODE so no noise in the system
constants = np.array([tau0, I1, sigma])
x_init=-2.5
z_init=3.5
init_conditions = np.array([x_init, z_init])
eta_true = np.ones(nn)*hz_val
eta_true[ez_idx] = ez_val
eta_true[pz_idx] = pz_val
K_true=1. # global copuling parameters
params_true = np.append(eta_true, K_true)
Sim = VEP2Dmodel(params_true, constants, init_conditions, SC, dt, ts)
X=Sim[0:nn*nt].reshape(nn, nt)
Z=Sim[nn*nt:2*nn*nt].reshape(nn, nt)
X_obs=X

# residual vector.
# cost_function returns ||R||, so the residual is (X_model - X_obs) flattened.
# nl2sol consumes it through the C interface (residuals_function is optional:
# without it the interface still works in cost-only mode).
def residuals_function(params):

    Sim = VEP2Dmodel(params, constants, init_conditions, SC, dt, ts)
    X_model = Sim[0:nn*nt].reshape(nn, nt)

    return (X_model - X_obs).ravel().tolist()


# ANALYTICAL residual Jacobian, by forward sensitivities of the Euler scheme.
# Returns J in COLUMN-MAJOR order (m x p), which is what NL2SOL's calcj_ expects.
def residuals_jacobian_function(params):

    par = np.asarray(params, dtype=np.float64)
    p_ = par.size
    nn_ = SC.shape[0]
    nt_ = ts.shape[0]
    eta_ = par[0:nn_]
    K_ = par[-1]
    tau0_, I1_ = constants[0], constants[1]

    rowsum = SC.sum(axis=1)
    x = np.zeros((nn_, nt_))
    z = np.zeros((nn_, nt_))
    x[:, 0] = init_conditions[0]
    z[:, 0] = init_conditions[1]

    # sensitivities of the state with respect to the parameters; zero at t=0
    # because the initial conditions are constant
    Sx = np.zeros((nn_, p_))
    Sz = np.zeros((nn_, p_))
    J = np.zeros((nn_ * nt_, p_))

    eye_eta = np.eye(nn_)

    for t in range(nt_ - 1):
        xt = x[:, t]
        zt = z[:, t]
        gx = SC @ xt - rowsum * xt

        dx = 1.0 - xt**3 - 2.0 * xt**2 - zt + I1_
        dz = (4.0 * (xt - eta_) - zt - K_ * gx) / tau0_

        ddx_dx = -3.0 * xt**2 - 4.0 * xt
        dgx_S = SC @ Sx - rowsum[:, None] * Sx

        Sx_n = Sx + dt * (ddx_dx[:, None] * Sx - Sz)
        Sz_n = Sz + dt * ((4.0 * Sx - Sz - K_ * dgx_S) / tau0_)

        # direct terms of the parameters
        Sz_n[:, 0:nn_] -= dt * (4.0 / tau0_) * eye_eta
        Sz_n[:, -1] -= dt * gx / tau0_

        x[:, t + 1] = xt + dt * dx
        z[:, t + 1] = zt + dt * dz
        Sx, Sz = Sx_n, Sz_n

        J[np.arange(nn_) * nt_ + (t + 1), :] = Sx

    return J.ravel(order="F").tolist()


# cost function
def cost_function(params):
    
    Sim =VEP2Dmodel(params, constants, init_conditions, SC, dt, ts)
    X_model=Sim[0:nn*nt].reshape(nn, nt)
        
    RMSE=np.sqrt(np.sum((X_model-X_obs)**2))

    return RMSE
  
