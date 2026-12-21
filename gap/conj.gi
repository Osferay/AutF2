ExponentOfBraidWord := function( b )
	local e, i;

	if IsEmpty( b ) then
		return 0;
	fi;

	if b[1] = 4 then
		e := 6;
	else
		if b[1] > 0 then
			e := 1;
		else
			e := -1;
		fi;
	fi;

	for i in [2..Length(b)] do
		if b[i] > 0 then
			e := e + 1;
		else
			e := e - 1;
		fi;
	od;

	return e;

end;

ProductAutomorphismsOfF2ByWord := function( gens, word )
	local new, w, i, j, aut, inv, p;

	new := [];
	w   := List( gens, WordOfAutomorphismOfF2 );
	for i in [1..Length( word )] do
		p := ShallowCopy( w[ AbsInt(word[i]) ] );
		if word[i] > 0 then
			new := Concatenation( new, p );
		else
			for j in [1..Length( p )] do
				if IsInt( p[j] ) then
					p[j] := -1*p[j];
				fi;
			od;
			new := Concatenation( new, Reversed( p ) );
		fi;
	od;
	
	aut := AutomorphismOfF2( gens[1]!.source, new );

	return aut;
end;

ConjugacySpecialAutomorphismOfF2 := function( a, b )
	local	e, b1, b2, j, conj, v, d, a1, f, z0, h0;

	b1 := LeftCanonicalFormOfAutomorphismOfF2( a );
	b2 := LeftCanonicalFormOfAutomorphismOfF2( b );
	b1 := WordOfSpecialAutomorphismOfF2ToBraidWord( b1 );
	b2 := WordOfSpecialAutomorphismOfF2ToBraidWord( b2 );
	e  := ExponentOfBraidWord( b1 )-ExponentOfBraidWord( b2 );

	if e mod 12 <> 0 then
		return false;
	else
		e := e/6;
		if e > 0 then 
			b2 := Concatenation( b2, ListWithIdenticalEntries( e, 4 ) );
		else
			b2 := Concatenation( b2, ListWithIdenticalEntries( AbsInt(e), -4 ) );
		fi;
	fi;
	
	j  := rec( word1 := b1, word2 := b2 );
	AutF2WriteJSON( j );
	AutF2CallCpp( "conj" );
	conj := AutF2ReadJSON();

	if IsBool( conj[1] ) then
		return false;
	else
		conj := BraidWordToWordOfSpecialAutomorphismOfF2( conj );
		return AutomorphismOfF2ByLCF( a!.source, conj );
	fi;
	
end;

AutF2_ReduceToQuestion2 := function( b, v, b1 )

	local	z, a1, t, cent, gens, M, w, t0, i, f, z0;

	z  := b1^-1*b^-1*b1*b*v;
	a1 := b^b1;
	t  := ConjugacySpecialAutomorphismOfF2( a1^2, (a1*z)^2 );

	if IsBool(t) then
		return false;
	fi;

	cent := CentralizerSpecialAutomorphismOfF2( a1^2 );
	gens := List( cent, MatrixRepresentationOfAutomorphismOfF2 );
	gens := ReduceParallelGeneratorSetSubgroupSL2Z( gens, cent );
	M := MatrixRepresentationOfAutomorphismOfF2( t^-1 );
	w := MembershipSubgroupSL2Z( gens[1], M );

	if IsBool(w) then
		return false;
	fi;
	Error();
	t0 := ProductAutomorphismsOfF2ByWord( gens[2], w );
	f  := t0*t;

	if not IsInnerAutomorphismOfF2( f ) then
		Error( "f should be a conjugacy automorphism.");
	fi;

	z0  := f*z^-1*a1^-1*f^-1*a1;

	if IsInnerAutomorphismOfF2( z0 ) then
		z0 := ConjugacyElementInnerAutomorphismOfF2( z0 );
		return [a1, z0, f];
	else
		Error( "z0 has to be a conjugacy automorphism");
	fi;

end;

AutF2_WordEqualToInverseBySigma := function( F, i, w )
	local sigma, r, s, sym;

	if i = 1 then
		sigma := AutomorphismOfF2( F, [ "s" ] );
	elif i = 2 then
		sigma := AutomorphismOfF2( F, [ 1, 2, 3, 1, 2, 3 ] );
	elif i = 3 then
		sigma := AutomorphismOfF2( F, [ "s", 1, 2, 3 ] );
	else
		Error( "i has to be 1,2 or 3.");
	fi;

	if ImageByAutomorphismOfF2( sigma, w ) <> w^-1 then
		return fail;
	fi;

	r := LetterRepAssocWord( w );
	s := NumberSyllables( w );

	if IsEvenInt( Length(r) ) then
		r := r{[1..Length(r)/2]};
		return rec( w1 := AssocWordByLetterRep( FamilyObj(w), r ), sym := One(F) );
	
	else
		if r = 1 then
			return rec( w1:= One(F), sym := w );
		fi;

		sym := r[(Length(r)+1)/2];
		r   := r{[1..(Length(r)-1)/2]};
		if sym < 0 then
			Add( r, sym );
			sym := AbsInt( sym );
		fi;
		return rec( w1 := AssocWordByLetterRep( FamilyObj(w), r ), sym := AssocWordByLetterRep( FamilyObj(w), [sym] ) );
	fi;
end;

AutF2_WordConjugateToInverseBySigma := function( F, i, w )
	local sigma, u, u1, w0, w1, w2;

	if i = 1 then
		sigma := AutomorphismOfF2( F, [ "s" ] );
	elif i = 2 then
		sigma := AutomorphismOfF2( F, [ 1, 2, 3, 1, 2, 3 ] );
	elif i = 3 then
		sigma := AutomorphismOfF2( F, [ "s", 1, 2, 3 ] );
	else
		Error( "i has to be 1,2 or 3.");
	fi;

	u := RepresentativeAction( F, w^-1, ImageByAutomorphismOfF2( sigma, w ) );

	if IsBool( u ) then
		return fail;
	fi;

	u1 := AutF2_WordEqualToInverseBySigma( F, i, u );
	w0 := w^(u1.w1)*u1.sym;
	w1 := AutF2_WordEqualToInverseBySigma( F, i, w0 );
	w2 := w1.w1*w1.sym*ImageByAutomorphismOfF2( sigma, w1.w1^-1 )*u1.sym^-1;
	
	return rec( w2 := w2, w1 := w1.w1, sym := [ w1.sym, u1.sym ], u1 := u1.w1, u := u );
end;


ConjugacyClassFiniteAutomorphismOfF2 := function( aut )
	local	c, d, C, i, d1, z, w;

	if Order( aut ) = infinity then
		Error( "The automorphism has to be of finite order.");
	fi;

	if IsSpecialAutomorphismOfF2( aut ) then
		if Order( aut ) = 2 then
			c := AutomorphismOfF2( aut!.source, [ 1,2,3 ] )^2;
		elif Order( aut ) = 3 then
			c := AutomorphismOfF2( aut!.source, [ 1,2,3 ] );
		elif Order( aut ) = 4 then 
			c := AutomorphismOfF2( aut!.source, [ 1,1,2,3 ] );
		fi;
		
		d := ConjugacySpecialAutomorphismOfF2( aut, c );
		return rec( rep := c, conj := d );
		
	fi;

	C := ConjugacyGL2Z( [[0,1],[1,0]], MatrixRepresentationOfAutomorphismOfF2( aut ) );

	if not IsBool( C ) then
		c  := AutomorphismOfF2( aut!.source, [ "s" ] );
		i  := 1;
	else
		C  := ConjugacyGL2Z( [[1,0],[0,-1]], MatrixRepresentationOfAutomorphismOfF2( aut ) );
		c  := AutomorphismOfF2( aut!.source, [ "s",1,2,3 ] );
		i  := 3;
	fi;
	
	d1 := AutomorphismOfF2ByMatrix( aut!.source, C );
	z  := d1^-1*c^-1*d1*aut;

	z  := ConjugacyElementInnerAutomorphismOfF2( z );
	w  := ImageByAutomorphismOfF2( d1^-1, z );
	z  := AutF2_WordEqualToInverseBySigma( aut!.source, i, w );
	w  := ImageByAutomorphismOfF2( c, z.w1^-1 );

	if z.sym <> One( aut!.source ) then
		c := AutomorphismOfF2( aut!.source, [ "s", 1, 2, 3, -1, 3 ] );
		i := 4;
	fi;
	
	z  := InnerAutomorphismOfF2( aut!.source, w );
	d  := (z*d1)^-1;
	
	return rec( rep := c, conj := d, id := i );
	
end;

AutF2_SolveQuestion2Order2 := function( F, i, z )

	local sigma, w, r, p, w2, v, u, z1, z2, w1, s;

	if i = 1 then
		sigma := AutomorphismOfF2( F, [ "s" ] );
	elif i = 2 then
		sigma := AutomorphismOfF2( F, [ 1, 2, 3, 1, 2, 3 ] );
	elif i = 3 then
		sigma := AutomorphismOfF2( F, [ "s", 1, 2, 3 ] );
	else
		Error( "i has to be 1,2 or 3.");
	fi;

	w    := RootOfWordInF2( F, z );
	r    := w[2];
	w    := w[1];

	w2 := AutF2_WordConjugateToInverseBySigma( F, i, w );
	v  := w2.u1^-1;
	u  := w2.u^-1;
	z1 := w2.sym[2];
	z2 := w2.sym[1];
	w1 := w2.w1;
	w2 := w2.w2;

	if IsEvenInt( r ) then
		return rec( h := w^(-r/2), u := u );
	else
		p  := (r-1)/2;
		
		if z2 <> z1 then
			return false;
		fi;

		s := v^-1*z1*ImageByAutomorphismOfF2( sigma, v )*u;
		if s = s^0 then
			s := 0;
		else
			s := RootOfWordInF2( F, s );
			s := s[2];
		fi;
		
		if IsEvenInt( s ) then
			return rec( h := v^-1*w2^(-s/2)*w1^-1*w2^(s/2-p)*v, u := u );
		else
			return rec( h := v^-1*w2^(-1*(s+1)/2)*w1*w2^((s-1)/2-p)*v, u := u );
		fi;
	fi;
end;

ConjugacyAutomorphismOfF2Order2ModuloInn := function( a )

	local F, s1, s2, s3, S, A, C, c, i;

	F  := a!.source;
	s1 := AutomorphismOfF2( F, [ "s" ] );
	s2 := AutomorphismOfF2( F, [ 1, 2, 3, 1, 2, 3 ] );
	s3 := AutomorphismOfF2( F, [ "s", 1, 2, 3 ] );

	S  := List( [s1,s2,s3], MatrixRepresentationOfAutomorphismOfF2 );
	A  := MatrixRepresentationOfAutomorphismOfF2( a );

	for i in [1,2,3] do
		C := ConjugacyGL2Z( A, S[i] );

		if not IsBool( C ) then
			c := AutomorphismOfF2ByMatrix( F, C );
			return rec( c := c, i := i );
		fi;
	od;

end;

AutF2_SolveQuestion2 := function( a, z )

	local F, c, i, h, A, t, d, r, C, p, b, w, a0, A0;

	if z = z^0 then
		return z;
	fi;

	if ImageByAutomorphismOfF2( a, z ) <> z^-1 then
		return false;
	fi;

	F := a!.source;

	if Order( a ) = 2 then
		c := ConjugacyAutomorphismOfF2Order2ModuloInn( a );
		i := c.i;
		c := c.c;
		h := AutF2_SolveQuestion2Order2( F, i, ImageByAutomorphismOfF2( c, z ) );

		if IsBool(h) then
			return false;
		else
			return ImageByAutomorphismOfF2( c^-1, h.h );
		fi;
	fi;

	A := MatrixRepresentationOfAutomorphismOfF2( a );
	t := Trace( A^2 );
	d := DeterminantIntMat( A^2 );
	r := 1;

	if AbsInt(t) = 2 and d = 1 then
		C := ConjugacyClassParabolicMatrix( A ).rep;
		t := C[1][2]; 
		p := AutomorphismOfF2( F, [ -3, -2, 1, 2, 3 ] );
		b := ConjugacySpecialAutomorphismOfF2( a^2, p^t );

		if not IsBool( b ) then
			r := 2;
		fi;
	fi;
	
	if r = 1 then
		w := RootOfWordInF2( F, z );
		r := w[2];
		w := w[1];

		if IsEvenInt( r ) then	
			return w^(-r/2);
		else
			return false;
		fi;

	else
		a0 := a^b;
		A0 := MatrixRepresentationOfAutomorphismOfF2( a0 );
		if A0[1] = 1 then 
			return false;
		fi;
		h := AutF2_SolveQuestion2Order2( F, 2, ImageByAutomorphismOfF2( z ) );

		return ImageByAutomorphismOfF2( b^-1, h.h );
	fi;
end;	

InstallGlobalFunction( ConjugacyAutomorphismOfF2, function( a, b )
	local	b1, v, d, F, s3, B, C, i, j, a1, f, z0, h0, c,s, conj1, conj2, ReduceToQuestion1;

	ReduceToQuestion1 := function( a, b )

		local	F, A, B, C, c, v;

		F := a!.source;
		A := MatrixRepresentationOfAutomorphismOfF2( a );
		B := MatrixRepresentationOfAutomorphismOfF2( b );

		C := ConjugacyGL2Z( A, B );

		if IsBool( C ) then
			return false;
		fi;

		c := AutomorphismOfF2ByMatrix( F, C );

		v := b^-1*a^c;
		if IsInnerAutomorphismOfF2( v ) then
			return [v,c];
		else
			Error( "v should be a conjugacy automorphism.");
		fi;

	end;

	if ( IsSpecialAutomorphismOfF2( a ) and not IsSpecialAutomorphismOfF2( b ) ) or ( not IsSpecialAutomorphismOfF2( a ) and IsSpecialAutomorphismOfF2( b ) ) then
		return false;
	fi;

	if Order( a ) <> Order( b ) then
		return false;
	fi;

	if IsSpecialAutomorphismOfF2( a ) and IsSpecialAutomorphismOfF2( b ) then
		c := ConjugacySpecialAutomorphismOfF2( a, b );

		if not IsBool( c ) then
			return c;
		else
			s := AutomorphismOfF2ByLCF( a!.source, [ "s" ] );
			c := ConjugacySpecialAutomorphismOfF2( a, b^s );
			
			if not IsBool( c ) then
				return c*s;
			else
				return false;
			fi;
		fi;
	fi;

	if Order( a ) = 2 then
		conj1 := ConjugacyClassFiniteAutomorphismOfF2( a );
		conj2 := ConjugacyClassFiniteAutomorphismOfF2( b );
		if conj1.rep <> conj2.rep then
			return false;
		else
			return conj1.conj*conj2.conj^-1;
		fi;

	fi;

	v  := ReduceToQuestion1( a, b );

	if IsBool(v) then
		return false;
	fi;

	d  := v[2];
	v  := v[1];

	F  := a!.source;
	s3 := AutomorphismOfF2ByLCF( F, [1,2,1,3,2,3] );
	B  := MatrixRepresentationOfAutomorphismOfF2( b );
	C  := CentralizerGL2Z( B );

	for i in [0,1] do
		for j in [0..(C.exponent-1)] do	
			b1 := s3^i*AutomorphismOfF2ByMatrix( F, C.gen )^j;
			a1 := AutF2_ReduceToQuestion2( b, v, b1 );
			
			if not IsBool( a1 ) then
				f  := a1[3];
				z0 := a1[2];
				a1 := a1[1];
				
				h0 := AutF2_SolveQuestion2( a1, z0 );

				if not IsBool(h0) then
					h0 := InnerAutomorphismOfF2( a!.source, h0 );
					return d*(b1*h0*f)^-1;
				fi;
			fi;
		od;
	od;

	return false;

end );