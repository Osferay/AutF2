F      := FreeGroup(2);
gens   := GeneratorsOfGroup( F );

t1     := [];
t2     := [];

for i in [1..100] do

    a    := RandomAutomorphismOfF2( F, 20 );
    b    := RandomAutomorphismOfF2( F, 20 );
    img1 := ImageOfBasisByAutomorphismOfF2( a );
    img2 := ImageOfBasisByAutomorphismOfF2( b );
    aa   := GroupHomomorphismByImagesNC( F, F, gens, img1 );
    bb   := GroupHomomorphismByImagesNC( F, F, gens, img2 );

    t    := Runtime();
    c    := a*b;
    t    := Runtime()-t;
    Add( t1, t );

    t    := Runtime();
    c    := aa*bb;
    t    := Runtime()-t;
    Add( t2, t );

od;
