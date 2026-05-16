function [StackRatioList,StackAngleOffList] = StackCheck(tList,StateList,Param)
diceNum=size(StateList,3);
XFormated=pagetranspose(reshape(StateList(:,1,:,:),3,diceNum,[]));
StackAngleOffList=zeros(length(tList),1);
StackRatioList=zeros(length(tList),1);
for k=1:length(StateList)
 [V,D]=eig(cov(XFormated(:,:,k)),'Vector');
 [FirstPCVar,ind]=max(D);
 Oc=Param.Oc(tList(k),Param);
 StackAngleOffList(k)=acos(abs(V(:,ind)'*Oc(:,3)));
 StackRatioList(k)=FirstPCVar/sum(D);
end


end

