DeclareCategory( "IsEndomorphismOfF2", IsObject);

DeclareCategoryCollections( "IsEndomorphismOfF2" );
DeclareRepresentation( "RepEndomorphismOfF2", 
                        IsAttributeStoringRep, 
                        ["freeGroup", "map"] );
DeclareAttribute( "EndomorphismOfF2Family", IsFamily );
DeclareOperation("EndomorphismOfF2", [ IsGroupHomomorphism ] );
DeclareAttribute( "ImageOfBasisByEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareProperty( "IsInjectiveEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareProperty( "IsSurjectiveEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareOperation( "ImageByEndomorphismOfF2", [IsEndomorphismOfF2, IsAssocWordWithInverse] );
DeclareAttribute( "ImageOfEndomorphismOfF2", IsEndomorphismOfF2 );
