function [State_dot] = ODEncubeincylontable(t,State,Param)
%Unpack State
cubeNum=size(State,3);
X=State(:,1,:);% dice centers of mass
V=State(:,2,:);% dice center of mass velocities
W=State(:,3,:);% dice angular velocities
O=State(:,4:6,:);% dice orientation matrices

%Unpack Param
P_base=Param.P_base;
P_mesh=Param.P_mesh;
S=Param.S;%m
K=Param.K;%N/m
M=Param.M;%kg
I=(1/6)*M*S^2;% kg*m^2
B=Param.B;
H=Param.H;
Diam=Param.Diam;
dOffset=Param.dOffset;
fricCoef=Param.fricCoef;
sigSlope=Param.sigSlope;
softScl=Param.softScl;
Xc=Param.Xc(t,Param);
Oc=Param.Oc(t,Param);
Vc=Param.Vc(t,Param);
Wc=Param.Wc(t,Param);
Xp=Xc+Oc(:,3)*H;
Vp=Vc+H*cross(Wc,Oc(:,3));
Xtable=Param.Xtable(Param);
Otable=Param.Otable;
Vtable=Param.Vtable;
Wtable=Param.Wtable;


Fgrav=M*9.81*[0;0;-1];%gravity
F=reshape(Fgrav*ones(1,cubeNum),3,1,cubeNum);
T=zeros(3,1,cubeNum);

% compute forces/torques on the dice due to interacions between dice
combos=nchoosek(1:cubeNum,2);
for k=1:size(combos,1)%loops through all dice pairs
    X1=X(:,:,combos(k,1)); X2=X(:,:,combos(k,2));
    V1=V(:,:,combos(k,1)); V2=V(:,:,combos(k,2));
    O1=O(:,:,combos(k,1)); O2=O(:,:,combos(k,2));
    W1=W(:,:,combos(k,1)); W2=W(:,:,combos(k,2));
    dF=zeros(3,1,2);
    dT=zeros(3,1,2); 
    if norm(X1-X2)<S*sqrt(3)
        [dF1,dT1,dF2,dT2]=CubeToCube_SurfaceMesh(X1,V1,O1,W1,X2,V2,O2,W2,K,B,fricCoef,dOffset,sigSlope,softScl,P_mesh,S,1);%cube to cube contact forces and torques
        dF=dF+cat(3,dF1,dF2);
        dT=dT+cat(3,dT1,dT2);
    end
    
    F(:,:,combos(k,:)) =F(:,:,combos(k,:))+dF; 
    T(:,:,combos(k,:)) =T(:,:,combos(k,:))+dT; 
end
%compute forces/torques on the dice due to interactions with the cup and table 
for k=1:cubeNum
    Xk=X(:,:,k);
    Vk=V(:,:,k);
    Ok=O(:,:,k);
    Wk=W(:,:,k);
    %corner to table interactions
    [dFk,dTk]=CornerToPlane(Xk,Vk,Ok,Wk,Xtable,Vtable,Otable(:,3),Wtable,K,B,fricCoef,dOffset,sigSlope,P_base,S);
    F(:,:,k) = F(:,:,k)+dFk;
    T(:,:,k) = T(:,:,k)+dTk;
    %corner to top plane interactions
    [dFk,dTk]=CornerToPlane(Xk,Vk,Ok,Wk,Xp,Vp,-Oc(:,3),Wc,K,B,fricCoef,dOffset,sigSlope,P_base,S);
    F(:,:,k) = F(:,:,k)+dFk;
    T(:,:,k) = T(:,:,k)+dTk;
    %corner to tube interactions
    [dFk,dTk]=CornerToTube(Xk,Vk,Ok,Wk,Xc,Vc,Oc,Wc,K,B,fricCoef,dOffset,sigSlope,P_base,S,Diam);
    F(:,:,k) = F(:,:,k)+dFk;
    T(:,:,k) = T(:,:,k)+dTk;
    
end
    %compute dice state derivatives based on forces/torques 
    X_dot=V;
    V_dot=F/M;
    W_dot=T/I;
    O_dot=pagemtimes(cMat(W),O);

State_dot=[X_dot,V_dot,W_dot,O_dot];
end
