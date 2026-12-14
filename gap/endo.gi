InstallMethod(EndomorphismOfF2Family,
    "for a family",
    [ IsFamily ],
    function( Fam )
        local F;

        F:= NewFamily( "EndomorphismOfF2Family", IsEndomorphismOfF2 );

        if HasCharacteristic( Fam ) then
            SetCharacteristic( F, Characteristic( Fam ) );
        fi;

        return F;
    end 
);


#! @Description
#! Constructor of the endomorphism object given an group homomorphism with source and range the free group of rank 2. 
#! @Arguments map
InstallMethod( EndomorphismOfF2, 
    "for a transformation",
    [ IsGroupHomomorphism ],
    function( map )
        local endo;

        if not IsFreeGroup( Source( map ) ) or not ( Source( map ) = Range( map ) ) or ( Rank( Source( map ) ) <> 2 ) then
            return fail;
        fi;

        endo := rec( freeGroup := Source( map ), map := map );
        endo := Objectify( NewType( EndomorphismOfF2Family( FamilyObj( endo ) ), IsEndomorphismOfF2 and RepEndomorphismOfF2 ),
                       endo ) ;

        return( endo );
    end  
);

#! @Description
#! Constructor of the endomorphism object given an group homomorphism with source and range the free group of rank 2. 
#! @Arguments F, imgs
InstallOtherMethod( EndomorphismOfF2, 
    "for a free group and the images of the basis elements of an endomorphism", 
    [ IsFreeGroup, IsList ], 
    function( F, imgs ) 
      
        return EndomorphismOfF2( GroupHomomorphismByImagesNC( F, F, GeneratorsOfGroup(F), imgs ) );

    end 
);

InstallMethod( ImageOfBasisByEndomorphismOfF2, "for an endomorphism of F2", [ IsEndomorphismOfF2 ],
	function( endo )
		return GeneratorsOfGroup( Image(endo!.map) );	
end );

InstallMethod( PrintObj, "for an endomorphism of F2", [ IsEndomorphismOfF2 ],
    function( endo )
		local gens, imgs;

		gens := GeneratorsOfGroup( endo!.freeGroup );
		imgs := ImageOfBasisByEndomorphismOfF2( endo );

		Print( gens[1], " -> ", imgs[1], "\n" );
		Print( gens[2], " -> ", imgs[2] );
    end 
);

InstallMethod( IsInjectiveEndomorphismOfF2, 
	"for an endomorphism of F2",
	[ IsEndomorphismOfF2 ],
	function( endo )
        local img;

        img := ImageOfBasisByEndomorphismOfF2( endo );
        if Comm( img[1], img[2] ) = One( endo!.freeGroup ) then
            return false;
        else
            SetIsInjective( endo!.map, true );
            return true;
        fi;
end);

InstallMethod( IsSurjectiveEndomorphismOfF2, 
	"for an endomorphism of F2",
	[ IsEndomorphismOfF2 ],
	function( endo )
        local img, gens, conj;

        img := ImageOfBasisByEndomorphismOfF2( endo );
        gens := GeneratorsOfGroup( endo!.freeGroup );

        conj := RepresentativeAction( endo!.freeGroup, Comm( img[1], img[2] ), Comm( gens[1], gens[2] ) );

        if not IsBool( conj ) then
            SetIsBijective( endo!.map, true );
            return true;
        fi;

        conj := RepresentativeAction( endo!.freeGroup, Comm( img[1], img[2] ), Comm( gens[2], gens[1] ) );

        if not IsBool( conj ) then
            SetIsBijective( endo!.map, true );
            return true;
        fi; 

        return false;
end);

InstallMethod( ImageByEndomorphismOfF2,
    "for an endomorphism of F2",
    [ IsEndomorphismOfF2, IsAssocWordWithInverse ],
    function( endo, v )
        local map;

        map := endo!.map;

        return ImageElm( map, v );
    
    end  
);

InstallMethod( ImageOfEndomorphismOfF2, 
    "for an endomorphism of F2",
    [ IsEndomorphismOfF2 ],
    function( endo )
        local F, img, w1, w2;

        F   := endo!.freeGroup;
        img := ImageOfBasisByEndomorphismOfF2( endo );

        if img[1] = One( endo!.freeGroup ) and img[2] = One( endo!.freeGroup ) then
            return One( endo!.freeGroup );
        elif not IsInjectiveEndomorphismOfF2( endo ) then
            w1 := RootOfWordInF2( F, img[1] );
            w2 := RootOfWordInF2( F, img[2] );

            if w1[1] <> w2[1] then
                Error( "The endomorphism is injective and the method is not correct.");
            else
                return w1[1]^Gcd( w1[2], w2[2] );
            fi;
        else
            return NielsenReducedSet( img );
        fi;

end);

#! @BeginExample
S5 := SymmetricGroup(5);
#! Sym( [ 1 .. 5 ] )
Order(S5);
#! 120
#! @EndExample