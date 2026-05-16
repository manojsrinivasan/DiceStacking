function [F1,T1,F2,T2] = CubeToCube_SurfaceMesh(X1,V1,O1,W1,X2,V2,O2,W2,K,B,fricCoef,dOffset,sigSlope,softScl,P_mesh,S,runreverse)
r1_L1=0.5*S*P_mesh;% mesh points of penetrating cube in its local frame
r1=O1*r1_L1;
P1=X1+r1;% mesh points of penetrating cube in global frame
P1c2=P1-X2;
P1c2_L2=O2'*P1c2;% meshpoints of penetrating cube in the local frame of the penetrated cube
pen=.5*S-max(abs(P1c2_L2),[],1);% depth of penetration for all mesh points of the pentrating cube
I1=find(pen>=0);% indices of penetrating meshpoints (they are inside the penetrated cube)   
pen=pen(I1);
r1=r1(:,I1);
r1_L1=r1_L1(:,I1);
P1_dot=V1+cMat(W1)*r1;% velocity of penetrating meshpoints in the global frame
P1c2=P1c2(:,I1);
relV=P1_dot-V2-cMat(W2)*P1c2;% velocity of penetrating meshpoints relative to the pentrated cube
NormalsLocal=double(abs(r1_L1)==max(abs(r1_L1))).*sign(r1_L1);
Normals=O1*NormalsLocal;% unit vectors indicating the direction of normal force for each penetrating mesh point in the global frame 


Nresh=reshape(Normals,3,1,[]);NreshT=pagetranspose(Nresh);
relVresh=reshape(relV,3,1,[]);
relVnresh=pagemtimes(Nresh,pagemtimes(NreshT,relVresh));
relVtresh=relVresh-relVnresh;
relVtmag=vecnorm(relVtresh);
relVtmag(relVtmag==0)=1;
penresh=reshape(pen,1,1,[]);
FspringList=0.001*K*pagemtimes(Nresh,penresh);
FdampList=0.01*B*pagemtimes(relVnresh,(penresh.^2)./(penresh.^2+dOffset^2));
nFmag=vecnorm(FspringList+FdampList);
FrictionList=pagemtimes(relVtresh,(fricCoef*nFmag./relVtmag).*(-1+2./(1+exp(-2*sigSlope*relVtmag))));


FList=reshape(FspringList+FdampList+FrictionList,3,[],1);% force exerted from the pentrating cube onto the penetrated cube at each penetrating mesh point 

F2=sum(FList,2);% total force on penetrated cube
T2=sum(cross(P1c2,FList),2);% total torque on penerated cube

F1=-F2;% total force on penetrating cube
T1=sum(cross(r1,-FList),2);% total torque on penerating cube

%recompute forces and torques with the roles of the cubes reversed, add them to
%what we've already computed.
if runreverse ~= 0
    [F2r,T2r,F1r,T1r] = CubeToCube_SurfaceMesh(X2,V2,O2,W2,X1,V1,O1,W1,K,B,fricCoef,dOffset,sigSlope,softScl,P_mesh,S,0);
    F2=F2+F2r;
    T2=T2+T2r;
    F1=F1+F1r;
    T1=T1+T1r;
end

end

