function [Ao] = orthoV(A)
Ao=zeros(size(A));
for k=1:size(A,3)
    [U,~,V]=svd(A(:,:,k));
    Ao(:,:,k)=U*V';
end
end

