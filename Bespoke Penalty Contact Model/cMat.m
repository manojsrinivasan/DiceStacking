function [crossMat] = cMat(v)
d=size(v,3);
crossMat=[zeros(1,1,d) -v(3,:,:) v(2,:,:);
          v(3,:,:) zeros(1,1,d) -v(1,:,:);
         -v(2,:,:) v(1,:,:) zeros(1,1,d)];
     
     
end

