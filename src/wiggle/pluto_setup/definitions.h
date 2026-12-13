/* ===================================================================
 *  PLUTO 4.4 problem configuration: wiggle instability of spiral shocks
 *
 *  2D isothermal hydrodynamics in the local shearing frame of a spiral
 *  arm (Mandowara et al. 2022, MNRAS 513, 5052, Sect. 3.1).
 *  All physical parameters are runtime parameters set in pluto.ini
 *  (written by `wiggle prepare`), so this file never needs editing
 *  between runs.
 * =================================================================== */

#define  PHYSICS                        HD
#define  DIMENSIONS                     2
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     VECTOR
#define  COOLING                        NO
#define  RECONSTRUCTION                 LINEAR
#define  TIME_STEPPING                  RK2
#define  NTRACER                        0
#define  PARTICLES                      NO
#define  USER_DEF_PARAMETERS            9

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            ISOTHERMAL
#define  ENTROPY_SWITCH                 NO
#define  INCLUDE_LES                    NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  ROTATING_FRAME                 NO

/* -- user-defined parameters (labels) --
 *    The order must match the [Parameters] block of pluto.ini.     */

#define  CS                             0   /* isothermal sound speed c_s          */
#define  PHI0                           1   /* spiral potential amplitude Phi_0     */
#define  LX                             2   /* box size / arm spacing L_x           */
#define  FX                             3   /* external force, x component          */
#define  FY                             4   /* external force, y component (F)      */
#define  OMEGA                          5   /* rotation frequency Omega_0           */
#define  Q_SHEAR                        6   /* shear parameter q                    */
#define  VX_INFLOW                      7   /* inflow v_x (inflow-outflow runs only) */
#define  VY_INFLOW                      8   /* inflow v_y (inflow-outflow runs only) */

/* [Beg] user-defined constants (do not change this line) */


/* [End] user-defined constants (do not change this line) */
