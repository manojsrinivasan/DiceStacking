#@title installing dependencies
#!pip install mujoco

#@title installing dependencies
#!pip install mujoco

import time
import numpy as np
from scipy.spatial.transform import Rotation as R

import multiprocessing as mp

# Graphics and plotting.
#!pip install -q mediapy
import matplotlib.pyplot as plt

try:
  print('Checking that the installation succeeded:')
  import mujoco
  mujoco.MjModel.from_xml_string('<mujoco/>')
except Exception as e:
  raise e from RuntimeError(
      'Something went wrong during installation. Check the shell output above '
      'for more information.\n'
      'If using a hosted Colab runtime, make sure you enable GPU acceleration '
      'by going to the Runtime menu and selecting "Choose runtime type".')

print('Installation successful.')


# Utility Functions
# Utility Functions

# Hollow Cylinder Approximation Function
def GenerateHollowCylinder(ncyl = 100, height_final = 0.139, inner_rad = 0.05/2, outer_rad = 0.15/2,  rgba = np.array([1,0,0,0.02])):
  bodies = []
  depth = (height_final+0.01)/2 #half height passed to mujoco for generation
  density = 1000.
  cylRad = (outer_rad-inner_rad)/2
  internalRadius = inner_rad+cylRad
  angle_step = 2.*np.pi/ncyl

  for i in range(ncyl):
    tmpAngle = np.pi-i*angle_step
    tmpCenter = np.array([internalRadius*np.cos(tmpAngle),internalRadius*np.sin(tmpAngle),0])
    tmpSize = np.array([cylRad, depth])
    bodies.append( '<geom type="cylinder" rgba="1 1 1 .01" pos="' + np.array2string(tmpCenter)[1:-1] + '" size="' + np.array2string(tmpSize)[1:-1] +'" density="1000"/>')

  return bodies


#Forward Kinematics Functions
def ExpHomTrans(S,theta):
  skew_omega = np.array([[0, -S[2], S[1]],[S[2], 0, -S[0]],[-S[1], S[0], 0]])
  vel = np.array([S[3],S[4],S[5]]).T

  R = np.identity(3)+np.sin(theta)*skew_omega + (1-np.cos(theta))*(skew_omega @ skew_omega)
  p = np.array([(np.identity(3)*theta +(1-np.cos(theta))*skew_omega + (theta - np.sin(theta))*skew_omega @ skew_omega)@vel]).T

  T = np.append(np.append(R,p,axis=1),np.array([[0,0,0,1]]),axis=0)
  return(T)

def CupZAxis(armAngle,wristAngle,wristTilt):
  T = ExpHomTrans([0, 0, 1, 0, 0, 0],armAngle) @ ExpHomTrans([1, 0, 0, 0, 0, 0],wristAngle) @ ExpHomTrans([0,1,0,0,0,0],wristTilt)
  cyl_z = np.array([T[0,2],T[1,2],T[2,2]])
  return(T,cyl_z)


#@title Stack State Evaluation Metrics Function
def generateStackFeatures(dice_states, cyl_vector):
  [eig_val, eig_vec] = np.linalg.eig(np.cov(dice_states, rowvar=False))
  vIdx = np.argmax(eig_val)
  PC1_explained_var = eig_val[vIdx]/np.sum(eig_val)

  stack_angle_offset = np.abs(np.arccos(np.dot(cyl_vector, eig_vec[:,vIdx])/(np.linalg.norm(cyl_vector)*np.linalg.norm(eig_vec[:,vIdx]))))

  if stack_angle_offset > np.radians(150): #addresses flipping behavior - if the angle is near 180, stack and cup are still aligned
    stack_angle_offset = np.radians(180)-stack_angle_offset
    
  explained_variance_ratio = eig_val[vIdx] / np.var(np.linspace(0,3*0.016,4))
  return PC1_explained_var, stack_angle_offset, explained_variance_ratio
  # if PC1_explained_var < 0.80: #If the first principal component does not explain more than 95% of variance, dice are not aligned
  #   return 0

  # if np.abs(np.arccos(np.dot(cyl_vector, eig_vec[:,vIdx])/(np.linalg.norm(cyl_vector)*np.linalg.norm(eig_vec[:,vIdx])))) > 0.25: #if the dice are not aligned with the cylinder axis within 15 deg, dice are not stacked
  #   return 0

  # if eig_val[vIdx] / np.var(np.linspace(0,3*0.016,4)) > 1.2: #if PC1 explains more variance than a perfectly stacked PC, test fails
  #   return 0.5
  # return 1
 

def evaluateTrialStack(PC1_explained_variance, stack_angle_offset, explained_variance_ratio, start_idx = 79777):
  if np.min(PC1_explained_variance[start_idx:]) > 0.90 and np.mean(stack_angle_offset[start_idx:]) < 10 and np.max(stack_angle_offset[start_idx:]) < 25: #originally 0.95, 10, 20
    soft_stack = 1
    if np.max(explained_variance_ratio) < 1.2:
      hard_stack = 1
    else:
      hard_stack = 0
  else:
    soft_stack = 0
    hard_stack = 0

  return soft_stack, hard_stack


#@title MJCF XML String Generation with Initial Dice Location
#Adding
def GenerateMJCF(armAngle,wristAngle,wristTilt = 0, cup_height = 0.139):
  bodies = GenerateHollowCylinder(100,cup_height, 0.025, 0.07, np.array([1,0,0,1]))
  MJCF = """
  <mujoco>
    <asset>
      <texture name="grid" type="2d" builtin="checker" rgb1=".1 .2 .3"
      rgb2=".2 .3 .4" width="300" height="300" mark="none"/>
      <material name="grid" texture="grid" texrepeat=".01 .01"
      texuniform="true" reflectance=".2"/>
    </asset>

  <default>
    <geom solref=".0005 1.1"/>
  </default>


  <worldbody>
      <light name="light" pos="0 0 1"/>
      <geom name="floor" type="plane" pos="0 0 -0.24" size="3 3 .1" material="grid"/>

      <geom name="pole" type="cylinder" fromto="0 0 -0.24 0 0 -0.04" size=".04" rgba="0 0 1 1"/>
      <body name="arm_body" pos="0 0 0">
        <joint name="swing_arm" type="hinge" damping="1" axis="0 0 1"/>
        <geom name="arm" type="cylinder" fromto="0 0 0 0.23 0 0" density="1000"
        size=".04" rgba="1 1 1 1"/>
  """
  MJCF = MJCF+'\n<body name="wrist" pos=".3 0 '+ str((cup_height+0.01)/2) +'" euler = "0 ' + str(wristTilt) +' 0">"'
  MJCF=MJCF+'\n<joint name="swing_wrist" type="hinge" damping="0.1" pos="0 0 '+str(-(cup_height+0.01)/2)+'" axis="1 0 0"/> \n<geom type="cylinder" name="cap" size=".07" fromto="0 0 '+str(cup_height/2)+' 0 0 ' + str(cup_height/2+0.01)+'" density = "1000" rgba = "1 1 1 0.1"/> \n<geom type="cylinder" name="endcap" size=".07" fromto="0 0 '+str(-cup_height/2)+' 0 0 '+str(-cup_height/2-0.01)+'" density = "1000" rgba = "1 1 1 0.1"/>'
  for geom in bodies:
    MJCF=MJCF+'\n'+geom+'\n'
  MJCF = MJCF + '\n</body>\n</body>'

# determining dice starting positions - forward kinematics 
  S1 = np.array([0,0,1,0,0,0])
  S2 = np.array([1,0,0,0,0.24,0])
  S = np.array([S1,S2]).T
  M = np.array([[1,0,0,0.30],[0,1,0,0],[0,0,1,0.24],[0,0,0,1]])

  T1 = ExpHomTrans(S1,armAngle)
  T2 = ExpHomTrans(S2,wristAngle)
  T0B = (T1 @ T2) @ M

  d1_origin = np.array([0.29,-.01,0.08,1]).reshape(4,1)
  d2_origin = np.array([0.31,-0.01,0.08,1]).reshape(4,1)
  d3_origin = np.array([0.29,0.01,0.08,1]).reshape(4,1)
  d4_origin = np.array([0.31,0.01,0.08,1]).reshape(4,1)

  d1 = d1_origin
  d2 = d2_origin
  d3 = d3_origin
  d4 = d4_origin

  diceX0 = np.array([d1[0:-1],d2[0:-1],d3[0:-1],d4[0:-1]]).reshape(4,3) #initial dice positions for position calculations
  qw = np.sqrt(1 + T0B[0,0] + T0B[1,1] + T0B[2,2])/2
  qx = (T0B[2,1]- T0B[1,2])/(4*qw)
  qy = (T0B[0,2] - T0B[2,0])/(4*qw)
  qz = (T0B[1,0] - T0B[0,1])/(4*qw)

  quat = str(float(qw)) + ' ' + str(float(qx)) + ' ' + str(float(qy)) + ' ' +str(float(qz))

  #x,y,z coordinates of dice center in string format for XML generation
  dice_pos_list = [str(float(d1[0]))+' '+str(float(d1[1]))+' '+str(float(d1[2])),str(float(d2[0]))+' '+str(float(d2[1]))+' '+str(float(d2[2])),str(float(d3[0]))+' '+str(float(d3[1]))+' '+str(float(d3[2])),str(float(d4[0]))+' '+str(float(d4[1]))+' '+str(float(d4[2]))]

  for dice in range(4):
    tmp_str = '\n<body name = "dice' + str(dice) + '" quat = "' + quat+'">'
    #tmp_str = '\n<body name = "dice' + str(dice) +'">'
    tmp_str = tmp_str + '\n<freejoint/>\n<geom name = "dice'+ str(dice) +'"type="box" pos="' + str(dice_pos_list[dice]) + '" size="0.008 0.008 0.008" rgba="0 1 1 1" density="10"/>\n</body>'
    MJCF = MJCF + tmp_str
  endFileXML = """

  </worldbody>

  <actuator>
    <motor name="motor_arm" joint="swing_arm" gear="1" />
  </actuator>

  <actuator>
    <motor name="motor_wrist" joint="swing_wrist"  gear="1" />
  </actuator>

  <sensor>
    <framezaxis name="cup_z_vector" objtype="geom" objname="endcap" />
  </sensor>
  </mujoco>
  """
  MJCF=MJCF+endFileXML
  return MJCF, diceX0


#@title sim running
def simulateDice(wrist_tilt, f = 2, SimTime = 6, dwell_time = 1, SIMS_PER_TILT = 512):
  result_matrix = np.zeros([SIMS_PER_TILT,4])
  for simIt in range(SIMS_PER_TILT):
    tic = time.time()
    #generating arm and wrist angles from uniform distribution
    arm_angle = -np.random.default_rng().uniform(0.523599,0.872665)
    wrist_angle = np.random.default_rng().uniform(0,0.3926991)

    #generating MuJoCo Model and initializing simulation
    MJCF, dice0 = GenerateMJCF(arm_angle,wrist_angle,wrist_tilt)
    model = mujoco.MjModel.from_xml_string(MJCF)
    model.opt.timestep = 0.00005
    model.opt.integrator = 1 # setting simulation to RK4 integrator
    data = mujoco.MjData(model)

    #initial conditions
    model.qpos0[0] = 0
    model.qpos0[1] = 0
    data.qpos[0] = arm_angle
    data.qpos[1] = wrist_angle

    dice_state_storage = []
    stack_state = []
    PC1_explained_variance = []
    stack_cup_offset_angle = []
    explained_variance_ratio = []

    dice_states = data.xpos[3:-1]
    stacked = 0

    mujoco.mj_forward(model, data)

    while data.time < dwell_time: #settling time to allow dice to land at the bottom of the cylinder and set up initial position
      mujoco.mj_step(model, data)
      data.qpos[0] = arm_angle
      data.qvel[0] = 0
      data.qpos[1] = wrist_angle
      data.qvel[1] = 0


    while data.time-dwell_time <= SimTime: #running simulations for desired time
      mujoco.mj_step(model, data)
    # setting position and velocity of arm and wrist joint
      data.qpos[0] = arm_angle*np.cos(2*np.pi*f*(data.time-dwell_time))
      data.qvel[0] = -2*np.pi*f*arm_angle*np.sin(2*np.pi*f*(data.time-dwell_time))
      data.qacc[0] = -((2*np.pi*f)**2)*arm_angle*np.cos(2*np.pi*f*(data.time-dwell_time))
      data.qpos[1] = wrist_angle*np.cos(2*np.pi*f*(data.time-dwell_time))
      data.qvel[1] = -2*np.pi*f*wrist_angle*np.sin(2*np.pi*f*(data.time-dwell_time))
      data.qacc[1] = -((2*np.pi*f)**2)*wrist_angle*np.cos(2*np.pi*f*(data.time-dwell_time))

      dice_states = np.array([data.geom('dice0').xpos,data.geom('dice1').xpos,data.geom('dice2').xpos,data.geom('dice3').xpos])
      cyl_z_vector = np.array(data.sensor('cup_z_vector').data.copy())
      tmp_explained_var, tmp_offset_angle, tmp_ratio = generateStackFeatures(dice_states, cyl_z_vector)
      
      PC1_explained_variance.append(tmp_explained_var)
      stack_cup_offset_angle.append(tmp_offset_angle)
      explained_variance_ratio.append(tmp_ratio)
    
      # [eig_val, eig_vec] = np.linalg.eig(np.cov(dice_states, rowvar=False))
      # vIdx = np.argmax(eig_val)
      # PC1_explained_var = eig_val[vIdx]/np.sum(eig_val)
      
    soft_stack_value, hard_stack_value = evaluateTrialStack(PC1_explained_variance, stack_cup_offset_angle,explained_variance_ratio)
    
    toc = time.time()
    if simIt % 16 == 0:
      print('Iteration:', simIt)
      print('Iteration Speed:',toc-tic)
    result_matrix[simIt,:] = np.array([arm_angle, wrist_angle, soft_stack_value, hard_stack_value])

  np.savetxt(str(wrist_tilt)+"_Tilt.csv", result_matrix, delimiter=",")



if __name__ == '__main__':

  wrist_tilt_list = [15,22.5]
  p_list = []
  for tilt in wrist_tilt_list:
      p = mp.Process(simulateDice(wrist_tilt=tilt))
      p.start()
      p_list.append(p)

  for p in p_list:
      p.join()

  print("Done!")