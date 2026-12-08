DeclareCategory( "IsEndomorphismOfF2", IsObject);

DeclareCategoryCollections( "IsEndomorphismOfF2" );
DeclareRepresentation( "RepEndomorphismOfF2", 
                        IsAttributeStoringRep, 
                        ["freeGroup", "image"] );
DeclareAttribute( "EndomorphismOfF2Family", IsFamily );

#! @Description
#! Constructor of the endomorphism object given a word of endomorphisms. 
#! @Arguments F, f(x), f(y)
DeclareOperation("EndomorphismOfF2", [ IsFreeGroup, IsAssocWordWithInverse, IsAssocWordWithInverse ] );
DeclareAttribute( "ImagesEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareProperty( "IsInjectiveEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareProperty( "IsSurjectiveEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareAttribute( "ImageEndomorphismOfF2", IsEndomorphismOfF2 );