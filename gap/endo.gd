#! @Chapter Automorphisms
#! @Section Endomorphisms

DeclareCategory( "IsEndomorphismOfF2", IsObject);

DeclareCategoryCollections( "IsEndomorphismOfF2" );
DeclareRepresentation( "RepEndomorphismOfF2", 
                        IsAttributeStoringRep, 
                        ["freeGroup", "map"] );
DeclareAttribute( "EndomorphismOfF2Family", IsFamily );
#! @Description
#! Constructor of the endomorphism object given a group homomorphism <A>map</A>
#! with source and range the free group of rank 2, or given the free group
#! <A>F</A> of rank 2 and the images <A>imgs</A> of its generators.
#! @Arguments map
#! @Group EndomorphismOfF2
DeclareOperation("EndomorphismOfF2", [ IsGroupHomomorphism ] );
#! @Arguments F, imgs
#! @Group EndomorphismOfF2
DeclareOperation("EndomorphismOfF2", [ IsFreeGroup, IsList ] );
DeclareAttribute( "ImageOfBasisByEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareProperty( "IsInjectiveEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareProperty( "IsSurjectiveEndomorphismOfF2", IsEndomorphismOfF2 );
DeclareOperation( "ImageByEndomorphismOfF2", [IsEndomorphismOfF2, IsAssocWordWithInverse] );
DeclareAttribute( "ImageOfEndomorphismOfF2", IsEndomorphismOfF2 );
