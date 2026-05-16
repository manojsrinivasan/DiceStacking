function [StateList,StackRatioList,StackAngleOffList] = RunTrial(Param)

%get IC for this run
Oi=Param.Oc(Param.tspan(1),Param)*Rot(3,Param.ICrot);
Xi=Oi*Param.XiBase+Param.Xc(Param.tspan(1),Param);
Xi=reshape(Xi,3,1,[]);
Oi=cat(3,Oi,Oi,Oi,Oi);
Statei=[Xi,zeros(3,2,4),Oi];

[tList,StateList] = myRKwithreortho(@ODEncubeincylontable,Param.tspan,Statei,Param);

[StackRatioList,StackAngleOffList] = StackCheck(tList,StateList,Param);


end

