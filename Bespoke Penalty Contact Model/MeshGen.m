function [Mesh] = MeshGen(meshNum)
edge=[linspace(-1,1,meshNum);-ones(2,meshNum)];
edge=edge(:,2:end-1);
face=edge;
for k=1:meshNum-1
face=[face, edge+k*[0;2/(meshNum-1);0]];
end
facePairXY=[face,face+[0;0;2]];
facePairYZ=Rot(2,pi/2)*Rot(3,pi/2)*facePairXY;
facePairXZ=Rot(1,pi/2)*Rot(3,pi/2)*facePairXY;

Mesh=[facePairXY facePairYZ facePairXZ];

end

