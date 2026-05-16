function [] =AnimateCubes_projectedrim(Results,Param,dilation,frameRate,fileName,rotate)

XList=Results.StateList(:,1,:,:);
OList=Results.StateList(:,4:6,:,:);
Xtable=Param.Xtable(Param);
S=Param.S;
P_base=Param.P_base;
tspan=Param.tspan;
for k=1:length(tspan)
    XcList(:,:,k)=Param.Xc(tspan(k),Param);
    OcList(:,:,k)=Param.Oc(tspan(k),Param);

end
vertnum=100;
cylang=linspace(0,2*pi(),vertnum+1);
cylang=cylang(1:end-1)';
Pc_base=[cos(cylang) sin(cylang) zeros(size(cylang));...
    cos(cylang) sin(cylang) 2*ones(size(cylang))*Param.H/Param.Diam]'*Param.Diam/2;
Fc_Mat=[1:vertnum;...
    vertnum+1:2*vertnum];

F_Mat= [1 2 3 4;
    1 4 8 5;
    1 2 6 5;
    3 2 6 7;
    3 7 8 4;
    7 6 5 8];
zmin=Param.Xtable(Param);

axlims=[0 .4 -.3 .4 zmin(3) .15];

NumCubes=size(XList,3);
NumSteps=length(XList);
vidTf=(tspan(end)-tspan(1))*dilation;
skipNum=max(round(NumSteps/(vidTf*frameRate)),1);

figHandle=figure();
for j=1:NumCubes

    Verts=(S*0.5*OList(:,:,j,1)*P_base+XList(:,:,j,1))';

    H(j)= patch('Vertices',Verts,'Faces',F_Mat,'FaceVertexCData',hsv(6),'FaceColor','flat');
    axis equal
    axis([-.3 .3 -.3 .3 0 .1])
    view([-37.5 30])
end
Verts=(OcList(:,:,1)*Pc_base+XcList(:,:,1))';
H(NumCubes+1)= patch('Vertices',Verts,'Faces',Fc_Mat,'FaceVertexCData',hsv(2),'FaceColor','flat','FaceVertexAlphaData',[0;1],'FaceAlpha','flat');

%viewAzim=linspace(-37.5,-37.5-180,NumFrames);
frameNum=1;
for k=1:skipNum:NumSteps

    cylPts=OcList(:,:,k)*Pc_base+XcList(:,:,k);

    rimPts=cylPts(:,1:end/2);

    rimPts=rimPts+ OcList(:,3,k)*(Xtable(3)-rimPts(3,:))/OcList(3,3,k);

    cylPts(:,1:end/2)=rimPts;

    Verts=cylPts';
    H(NumCubes+1).Vertices=Verts;



    for j=1:NumCubes

        Verts=(S*0.5*OList(:,:,j,k)*P_base+XList(:,:,j,k))';
        H(j).Vertices=Verts;
        axis equal
        axis(axlims)
        if rotate
            view([viewAzim(k) 30])
        end
        grid on

    end

    %pause(1/frameRate);
    %drawnow
    FlipBook(frameNum)=getframe(figHandle,[10,10,520,400]);
    frameNum=frameNum+1;
end

Writer=VideoWriter(fileName,'MPEG-4');

Writer.FrameRate = frameRate;
Writer.Quality = 100;
open(Writer);
writeVideo(Writer,FlipBook);
close(Writer);





end