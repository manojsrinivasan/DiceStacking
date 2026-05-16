clc;close all;clear;
% this code runs a single dice stacking trial in our bespoke framework. the
% code will produce an animation of the trial  

% set parameters that we varied from trial to trial in our probe (currently set to
% values that produce stacking)
Param.Omega=2*2*pi;% oscilation frequency in rad/sec
Param.A=43*(pi/180);% arm oscillation amplitude in rad
Param.Awrist=12*(pi/180);% wrist oscillaion amplitude in rad
Param.Theta=15*(pi/180);% static radial wrist tilt in rad

% set animation parameters
dilation=10;% how many times longer the saved video will be than the actual trial would be (actual trial would take 2.2 seconds)
frameRate=60;% video frame rate 
fileName='Animation';% file name for the output MP4

%% set all other model paramters

%randomize the dice initial conditions
ICrotrng=[0 90]*pi/180;
Param.ICrot=ICrotrng(1)+rand*diff(ICrotrng); % controls orientation of the dice in the air, before being dropped and allowed to settle  
%set base Params (that dont change from trial to trial)
Param.P_base= [1 1 -1 -1 1 1 -1 -1;
    1 -1 -1 1 1 -1 -1 1;
    1 1 1 1 -1 -1 -1 -1];
Param.MeshNum=30;
Param.P_mesh=[Param.P_base, MeshGen(Param.MeshNum)];
Param.DiceNum=4;
Param.DampingRatio=.02;
Param.L=.3;%reciprocating arm length m
Param.S=.016;%m
Param.K=2500;%N/m
Param.M=.004;%kg
Param.B=Param.DampingRatio*2*sqrt(Param.M*Param.K);
Param.sigSlope=40;
Param.softScl=5;
Param.fricCoef=.2;
Param.dOffset=0.0001;
Param.H=(1+Param.DiceNum)*Param.S*sqrt(3);%cylinder height
Param.Diam=2*Param.S*sqrt(2)*1.1;%cylinder diameter
Param.phaseOS=pi/2;
Param.phaseAng= @(t,Param) Param.Omega*(t)*double(t>0)+Param.phaseOS;
Param.Xc= @(t,Param) Param.L*[cos(Param.A*sin(Param.phaseAng(t,Param)));...
    sin(Param.A*sin(Param.phaseAng(t,Param)));...
    0];
Param.Wc= @(t,Param) Param.Omega*(Param.A*cos(Param.phaseAng(t,Param))*[0;0;1]-Param.Awrist*cos(Param.phaseAng(t,Param))*Param.Xc(t,Param)/Param.L);
Param.Vc= @(t,Param) cross(Param.Wc(t,Param),Param.Xc(t,Param));
Param.Oc= @(t,Param) Rot(3,Param.A*sin(Param.phaseAng(t,Param)))*Rot(1,-Param.Awrist*sin(Param.phaseAng(t,Param)))*Rot(2,Param.Theta);
Param.Xtable=@(Param) nan2zero(0.5*Param.Diam*[0;0;-(sin(Param.Awrist)*tan(Param.Awrist)+cos(Param.Awrist)*sin(Param.Theta)^2)/sqrt(sin(Param.Theta)^2+tan(Param.Awrist)^2)]);
Param.Wtable=[0;0;0];
Param.Vtable=[0;0;0];
Param.Otable=eye(3);
pretime=.2;
finaltime=2;
freq=20000;
Param.tspan=linspace(-pretime,finaltime,round(freq*(finaltime+pretime)));
%set base initial cube center positions in the local cyliner frame
Param.XiBase=[1 -1 -1 1;...
    1 1 -1 -1;...
    1 1 1 1]*Param.S/2;
% set parameters relevent for automated assesment of stacking
testportion=.01;% stacking evaluated during the final 1% of the total trial duration
SRcuttoff=.95;% at least 95% of the Dice COM variance needs to be along PC1 for stacking
angcuttoff=10*pi/180;% angle between PC1 and cup axis needs to be less than 10 degrees for stacking
%% run the simulaion

tic;
[StateList,StackRatioList,StackAngleOffList] = RunTrial(Param);
Results.StateList=StateList;
Results.StackRatioList=StackRatioList;
Results.StackAngleOffList=StackAngleOffList;
%%
Results.stackTruthVal = StackCheck_binary(Results,testportion,SRcuttoff,angcuttoff);
runTime=toc;
% display stacking result
if Results.stackTruthVal
    disp('The dice formed a stack')
else
    disp('The dice did not form a stack')
end

%% animate results

AnimateCubes_projectedrim(Results,Param,dilation,frameRate,fileName,0)


%% plot a history of the stacking measures in time

figure()
subplot(2,1,1)
plot(Param.tspan,StackRatioList*100)
title('% of variance along 1st PC')

subplot(2,1,2)
plot(Param.tspan,StackAngleOffList*(180/pi))
title('angle between cup axis and 1st PC (deg)')
xlabel('time since start of oscillations (s)')
