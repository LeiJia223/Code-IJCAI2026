# UR5 Collision-Free Trajectory Tracking with Online Jacobian/Parameter Estimation (MATLAB)

## Operating Environment
Please ensure that the latest version of MATLAB is installed and includes all necessary toolboxes. All experiments were carried out in the MATLAB R2022a environment. The hardware platform is an Intel Core i7 - 12700kf CPU with 32 GB of memory, and the operating system is Microsoft Windows 10.

## Directory Structure
This repository contains a single simulation entry (`main.m`) and several helper functions:

- `main.m`  
  Main simulation script (trajectory generation, control loop, online estimation, obstacle avoidance, and visualization).

### Core Kinematics
- `getDHParams.m`  
  Returns UR5 DH parameters given joint configuration `q`.
- `DH2T.m`  
  Standard DH homogeneous transform `T(theta, d, a, alpha)`.
- `fkine.m`  
  Forward kinematics. Outputs transforms `T_all` and joint positions `o_all`.
- `computeJacobian.m`  
  Computes the translational Jacobian `J ∈ R^{3×6}` for end-effector position.
- `computeJacobianDot.m`  
  Approximates `Jdot` by finite differences along direction `u` (internally forms a `6×6` Jacobian; `main.m` uses the top 3 rows).

### Online Estimation
- `JacoPhi.m`  
  Constructs regressor/basis terms `(Phis, Phi, H)` for online estimation of the geometric/physical parameter vector `p_s`, and forms an estimated Jacobian proxy `J_cc`.

### Obstacle Geometry and Nearest-Point Jacobians
- `ur5_to_box.m`  
  Computes the closest point `obsBBox` on a fixed axis-aligned box obstacle to a sampled point on a selected link segment.
- `ur5_nearest_pc_jc.m`  
  Computes the closest point `pc` on a selected link segment to obstacle point `obsBBox`, and returns the corresponding Jacobian `Jc`.
- `obcompared.m`  
  Similar closest-point and Jacobian computation, with optional use of the identified parameter vector p_s to reconstruct internal kinematics and output Jces.

## How to Run
1. Put all `.m` files in the same folder (project root), or add the folder to MATLAB path.
2. In MATLAB, set the current folder to the project directory.
3. Run:
   ```matlab
   main
