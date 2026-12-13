/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Wiggle instability of galactic spiral shocks (PLUTO 4.4).

  Local 2D model of a gas flow through a spiral arm, in a frame
  co-rotating with the arm (Mandowara et al. 2022, MNRAS 513, 5052,
  eq. 1):

    dv/dt = -grad(Phi_s) - 2 Omega x v + q Omega v_x e_y + F (1 - q/2) e_y

  with the spiral potential Phi_s = Phi0 cos(2 pi x / Lx).

  The initial condition (steady-state shock + density noise) is computed
  in Python by `wiggle prepare` and read here from three binary files
  (rho0.dbl, vx10.dbl, vx20.dbl) defined on the grid in grid0.out.
  Every physical parameter is a runtime parameter in pluto.ini, so the
  same executable serves all simulations.

  x-boundaries:
    - periodic           (default, paper Sect. 3)
    - userdef at X1_BEG  (inflow of the unperturbed steady state;
                          used with outflow at X1_END)
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

static void ReadInputField(const char *fname, int nv, Data *d, Grid *grid);

/* ********************************************************************* */
void Init (double *v, double x1, double x2, double x3)
/*!
 * Set the isothermal sound speed. The flow itself is assigned in
 * InitDomain() from the files written by `wiggle prepare`.
 *********************************************************************** */
{
  g_isoSoundSpeed = g_inputParam[CS];

  v[RHO] = 1.0;
  v[VX1] = 0.0;
  v[VX2] = 0.0;
  v[VX3] = 0.0;
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*!
 * Overwrite the initial condition with the steady-state shock solution
 * (plus noise) computed in Python.
 *********************************************************************** */
{
  ReadInputField("rho0.dbl", RHO, d, grid);
  ReadInputField("vx10.dbl", VX1, d, grid);
  ReadInputField("vx20.dbl", VX2, d, grid);
}

/* ********************************************************************* */
static void ReadInputField(const char *fname, int nv, Data *d, Grid *grid)
/*!
 * Interpolate one cell-centred variable stored in a binary file
 * (double precision, x fastest) onto the computational domain.
 *********************************************************************** */
{
  int i, j, k, id;
  double *x1 = grid->x[IDIR];
  double *x2 = grid->x[JDIR];
  double *x3 = grid->x[KDIR];

  id = InputDataOpen((char *)fname, "grid0.out", "little", 0, CENTER);
  DOM_LOOP(k,j,i){
    d->Vc[nv][k][j][i] = InputDataInterpolate(id, x1[i], x2[j], x3[k]);
  }
  InputDataClose(id);
}

/* ********************************************************************* */
void Analysis (const Data *d, Grid *grid)
/*!
 * No runtime analysis: post-processing is done with `wiggle analyze`.
 *********************************************************************** */
{
}

/* ********************************************************************* */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid)
/*!
 * Inflow boundary at X1_BEG: impose the unperturbed steady state
 * (unit mass flux, rho * v_x = 1) using the values computed by
 * `wiggle prepare` and stored in pluto.ini.
 *********************************************************************** */
{
  int i, j, k;
  double vx_in = g_inputParam[VX_INFLOW];
  double vy_in = g_inputParam[VY_INFLOW];

  if (side == X1_BEG){
    X1_BEG_LOOP(k,j,i){
      d->Vc[RHO][k][j][i] = 1.0/vx_in;
      d->Vc[VX1][k][j][i] = vx_in;
      d->Vc[VX2][k][j][i] = vy_in;
    }
  }
}

#if BODY_FORCE != NO
/* ********************************************************************* */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*!
 * Acceleration in the frame of the spiral arm (paper eq. 1):
 *
 *   g_x =  2 Omega v_y + F_x - dPhi_s/dx
 *   g_y = (-2 Omega v_x + F_y) (1 - q/2)
 *
 * with dPhi_s/dx = -Phi0 (2 pi / Lx) sin(2 pi x / Lx).
 *********************************************************************** */
{
  double phi0  = g_inputParam[PHI0];
  double lx    = g_inputParam[LX];
  double fx    = g_inputParam[FX];
  double fy    = g_inputParam[FY];
  double omega = g_inputParam[OMEGA];
  double q     = g_inputParam[Q_SHEAR];
  double k     = 2.0*CONST_PI/lx;

  g[IDIR] =  2.0*omega*v[VX2] + fx + phi0*k*sin(k*x1);
  g[JDIR] = (-2.0*omega*v[VX1] + fy)*(1.0 - 0.5*q);
  g[KDIR] = 0.0;
}

/* ********************************************************************* */
double BodyForcePotential(double x1, double x2, double x3)
/*!
 * Not used (BODY_FORCE = VECTOR).
 *********************************************************************** */
{
  return 0.0;
}
#endif
