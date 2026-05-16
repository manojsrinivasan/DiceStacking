function [tList,StateList] = myRKwithreortho(ODEfun,tList,Statei,Param)
stepNum=length(tList)-1;
dt=tList(2)-tList(1);
sz=size(Statei);
StateList=zeros(sz(1),sz(2),sz(3),stepNum+1);
State=Statei;
StateList(:,:,:,1)=Statei;
for k=2:stepNum+1
    k1=ODEfun(tList(k-1),State,Param);
    
    st1=State+(dt/2)*k1;
    %st1(:,4:6,:)=orthoV(st1(:,4:6,:));
    k2=ODEfun(tList(k-1)+dt/2,st1,Param);
    
    st2=State+(dt/2)*k2;
    %st2(:,4:6,:)=orthoV(st2(:,4:6,:));
    k3=ODEfun(tList(k-1)+dt/2,st2,Param);
    
    st3=State+dt*k3;
    %st3(:,4:6,:)=orthoV(st2(:,4:6,:));
    k4=ODEfun(tList(k-1)+dt,st3,Param);
    
    State = State + dt*(k1 + 2*k2 + 2*k3 + k4)/6;
    
    State(:,4:6,:)=orthoV(State(:,4:6,:));
    
    StateList(:,:,:,k) = State;
end


end

