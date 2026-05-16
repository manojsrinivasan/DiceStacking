function [Anonan] = nan2zero(A)
A(isnan(A))=0; A(isinf(A))=0;
Anonan=A;
end