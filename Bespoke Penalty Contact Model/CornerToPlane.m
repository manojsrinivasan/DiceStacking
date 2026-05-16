function [F,T] = CornerToPlane(X,V,O,W,Xp,Vp,Np,Wp,K,B,fricCoef,dOffset,sigSlope,P_base,S)
r=0.5*O*S*P_base;
P=X+r;% cube vertices in global frame
rp=P-Xp;
dist=Np'*rp;
I=find(dist<0);%find indices of corners below the plane in the plane local frame
if ~isempty(I)
    r=r(:,I);
    rp=rp(:,I);
    dist=dist(I);
    relV=V+cMat(W)*r-Vp-cMat(Wp)*rp;
    relVn=Np*Np'*relV;
    relVt=relV-relVn;
    Fspring=-K*Np*dist;
    Fdamp=-B*relVn*diag((dist.^2)./(dist.^2+dOffset^2));
    Friction=zeros(3,length(I));
    for k=1:length(I)
        relVtmag=norm(relVt(:,k));
        if relVtmag > 0
            Friction(:,k)=-fricCoef*norm(Fspring(:,k)+Fdamp(:,k))*(relVt(:,k)/relVtmag)*(-1+2/(1+exp(-2*sigSlope*relVtmag)));
        end
    end
    Flist=Fspring+Fdamp+Friction;
    F=sum(Flist,2);
    Tlist=cross(r,Flist);
    T=sum(Tlist,2);
else
    F=zeros(3,1);
    T=zeros(3,1);
end

end

