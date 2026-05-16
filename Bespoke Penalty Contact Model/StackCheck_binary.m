function [truthVal_soft] = StackCheck_binary(Results,testportion,SRcuttoff,angcuttoff)
startind=round((1-testportion)*length(Results.StackRatioList));
SRList=Results.StackRatioList(startind:end);
angList=Results.StackAngleOffList(startind:end);
if min(SRList)>SRcuttoff && max(angList)<angcuttoff
    truthVal_soft= 1;


else
    truthVal=0;


end

end


