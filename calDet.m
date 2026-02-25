function Det=calDet(xy)
    dN=[-1 1 0 ; -1 0 1];
    Det=-det(xy'*dN');
end