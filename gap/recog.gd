#! @Chapter Relalgs
#! @Section Free groups
#! @Description
#! Decides whether $u$ and $v$ are automorphically equivalent in $F$.
#! @Arguments F, u, v
DeclareOperation( "AreAutomorphicEquivalent", [ IsFreeGroup, IsAssocWordWithInverse, IsAssocWordWithInverse ] );

#! @Chapter Automorphisms
#! @Section Automorphisms

#! @Description
#! Returns the left canonical form of <A>aut</A> as a list, in which
#! <C>1</C>, <C>2</C>, <C>3</C> stand for $\phi_1$, $\phi_2$, $\phi_3$,
#! <C>"s"</C> for $\sigma$ and <C>"d"</C> for $\Delta$.
#! @Arguments aut
DeclareOperation( "LeftCanonicalFormOfAutomorphismOfF2", [ IsAutomorphismOfF2 ] );
#! @Description
#! Returns an automorphism whose image in $\mathrm{GL}_2(\mathbb{Z})$ is the given matrix.
#! @Arguments F, M
DeclareOperation( "AutomorphismOfF2ByMatrix", [ IsFreeGroup, IsList ] );