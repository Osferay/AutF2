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

InstallMethod( EndomorphismOfF2, 
    "for a free group and the images of the basis elements of an endomorphism", 
    [ IsFreeGroup, IsAssocWordWithInverse, IsAssocWordWithInverse ], 
    function( F, a, b ) 
        local endo;
      
        endo := rec( freeGroup := F, image := [a,b] );

        endo := Objectify( NewType( EndomorphismOfF2Family( FamilyObj( endo ) ), IsEndomorphismOfF2 and RepEndomorphismOfF2 ),
                       endo ) ;
        return( endo );
    end 
);

InstallMethod( ImagesEndomorphismOfF2, "for an endomorphism of F2", [ IsEndomorphismOfF2 ],
	function( endo )
		return endo!.image;	
end );

InstallMethod( PrintObj, "for an endomorphism of F2", [ IsEndomorphismOfF2 ],
    function( endo )
		local gens, imgs;

		gens := GeneratorsOfGroup( endo!.freeGroup );
		imgs := ImagesEndomorphismOfF2( endo );

		Print( gens[1], " -> ", imgs[1], "\n" );
		Print( gens[2], " -> ", imgs[2] );
    end 
);

InstallMethod( IsInjectiveEndomorphismOfF2, 
	"for an endomorphism of F2",
	[ IsEndomorphismOfF2 ],
	function( endo )
        local img;

        img := ImagesEndomorphismOfF2( endo );
        if Comm( img[1], img[2] ) = One( endo!.freeGroup ) then
            return false;
        else
            return true;
        fi;
end);

InstallMethod( IsSurjectiveEndomorphismOfF2, 
	"for an endomorphism of F2",
	[ IsEndomorphismOfF2 ],
	function( endo )
        local img, gens, conj;

        img := ImagesEndomorphismOfF2( endo );
        gens := GeneratorsOfGroup( endo!.freeGroup );

        conj := RepresentativeAction( endo!.freeGroup, Comm( img[1], img[2] ), Comm( gens[1], gens[2] ) );

        if not IsBool( conj ) then
            return true;
        fi;

        conj := RepresentativeAction( endo!.freeGroup, Comm( img[1], img[2] ), Comm( gens[2], gens[1] ) );

        if not IsBool( conj ) then
            return true;
        fi; 

        return false;
end);

InstallMethod( ImageEndomorphismOfF2, 
    "for an endomorphism of F2",
    [ IsEndomorphismOfF2 ],
    function( endo )
        local F, img, w1, w2;

        F   := endo!.freeGroup;
        img := ImagesEndomorphismOfF2( endo );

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