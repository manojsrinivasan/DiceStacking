function [F,T] = CornerToTube(X,V,O,W,Xc,Vc,Oc,Wc,K,B,fricCoef,dOffset,sigSlope,P_base,S,diam)
r=0.5*O*S*P_base;
P=X+r;
rc=P-Xc;
rcAx=Oc(:,1:2)*Oc(:,1:2)'*rc;
dist=vecnorm(rcAx,2);
I=find(dist>diam/2);%find indecise of corners outside the cylinder
if ~isempty(I)
    r=r(:,I);
    rc=rc(:,I);
    rcAx= rcAx(:,I);
    dist=dist(I);
    N=rcAx*diag(1./dist);
    pen=dist-diam/2;
    relV=V+cMat(W)*r-Vc-cMat(Wc)*rc;
    relVresh=reshape(relV,3,1,[]);Nresh=reshape(N,3,1,[]);NreshT=pagetranspose(Nresh);
    relVn=reshape(pagemtimes(Nresh,pagemtimes(NreshT,relVresh)),3,[],1);
    relVt=relV-relVn;
    Fspring=-K*N*diag(pen);
    Fdamp=-B*relVn*diag((pen.^2)./(pen.^2+dOffset^2));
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

