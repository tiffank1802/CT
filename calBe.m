function Be=calBe(xy)
    dN=[-1 1 0 ; -1 0 1];
    DN=(inv(xy'*dN'))'*dN;
    Be=[DN(1,1) 0 DN(1,2) 0 DN(1,3) 0 ; 0 DN(2,1) 0 DN(2,2) 0 DN(2,3); DN(2,1) DN(1,1) DN(2,2) DN(1,2) DN(2,3) DN(1,3)];
end