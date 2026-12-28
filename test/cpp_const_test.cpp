#include <zeo/zeo.h>
#include <type_traits>

/* methods that do not modify objects are available for constant ones. */

void assert_const_box_sphere()
{
  zSphere3D sphere, sphere2;
  zBox3D box, box2;
  zAABox3D aabox;
  zAABox2D aabox2d;
  zVec3D cp;
  zVec2D cp2d;
  zMat3D inertia;
  const zVec3D p( 3, 0, 0 );
  const zVec2D p2d( 3, 0 );

  sphere.create( 1 );
  box.create( 2, 2, 2 );
  aabox.create( 2, 2, 2 );
  aabox2d.create( 2, 2 );
  const zSphere3D &cs = sphere;
  const zBox3D &cb = box;
  const zAABox3D &ca = aabox;
  const zAABox2D &ca2d = aabox2d;
  zAssert( C++::zSphere3D (const),
    zIsTiny( cs.closest( &p, &cp ) - 2 ) && zIsTiny( cs.signedClosest( &p, &cp ) - 2 ) && cs.signedClosest( p, &cp ) > 0 && zIsTiny( cs.signedDistanceFromPoint( &p ) - 2 ) && zIsTiny( cs.distanceFromPoint( &p ) - 2 ) &&
    !cs.pointIsInside( &p ) && zIsTiny( cs.volume() - 4*zPI/3 ) && cs.baryInertia( 1, &inertia ) && cs.baryInertiaMass( 1, &inertia ) &&
    cs.xform( ZFRAME3DIDENT, &sphere2 ) && cs.xformInv( ZFRAME3DIDENT, &sphere2 ) );
  zAssert( C++::zBox3D (const),
    zIsTiny( cb.closest( &p, &cp ) - 2 ) && zIsTiny( cb.signedClosest( &p, &cp ) - 2 ) && cb.signedClosest( p, &cp ) > 0 && zIsTiny( cb.signedDistanceFromPoint( &p ) - 2 ) && !cb.pointIsInside( &p ) &&
    zIsTiny( cb.volume() - 8 ) && zIsTiny( cb.depth() * cb.width() * cb.height() - 8 ) && zIsTiny( cb.span( zX ) - 2 ) &&
    cb.center()->isTol( 0 ) && cb.axis( zX )->isEqual( zVec3D( 1, 0, 0 ) ) && zIsTiny( cb.vert( 0 ).norm() - sqrt(3) ) &&
    cb.toAABox3D() == ca && cb.xform( ZFRAME3DIDENT, &box2 ) );
  zAssert( C++::zAABox3D (const),
    zIsTiny( ca.closest( &p, &cp ) - 2 ) && !ca.pointIsInside( &p ) && zIsTiny( ca.volume() - 8 ) && ca.center().isTol( 0 ) &&
    ca.xMin() == -1 && ca.zMax() == 1 && zIsTiny( ca.vert( 0 ).norm() - sqrt(3) ) );
  zAssert( C++::zAABox2D (const),
    zIsTiny( ca2d.closest( &p2d, &cp2d ) - 2 ) && !ca2d.pointIsInside( &p2d ) && zIsTiny( ca2d.area() - 4 ) && ca2d.center().isTol( 0 ) );
}

void assert_const_poly()
{
  zPH3D ph;
  zPG2D pg;
  zBox3D box;
  zVec3D cp;
  zVec2D cp2d;
  const zVec3D p( 3, 0, 0 );
  const zVec2D p2d( 2, 0.25 );

  box.create( 2, 2, 2 );
  zBox3DToPH( &box, &ph );
  const zPH3D &c = ph;
  zAssert( C++::zPH3D (const),
    c.numVert() == 8 && c.numFace() == 12 && c.vert( 0 ) == ph.vert( 0 ) && c.face( 1 ) == ph.face( 1 ) && c.faceVert( 1, 2 ) == ph.faceVert( 1, 2 ) &&
    zIsTiny( c.faceNorm( 0 )->norm() - 1 ) && zIsTiny( c.closest( p, &cp ) - 2 ) && zIsTiny( c.signedClosest( p, &cp ) - 2 ) && c.signedClosest( &p, &cp ) > 0 && zIsTiny( c.signedDistanceFromPoint( p ) - 2 ) && !c.pointIsInside( p ) &&
    zIsTiny( c.volume() - 8 ) && c.barycenter().isTol( zTOL ) && c.aabb().volume() == 8 && c.contigVert( p ) );

  pg.alloc( 3, 1 );
  pg.vert( 1 )->create( 1, 0 );
  pg.vert( 2 )->create( 0, 1 );
  zTri2DCreate( pg.face( 0 ), pg.vert( 0 ), pg.vert( 1 ), pg.vert( 2 ) );
  const zPG2D &cg = pg;
  zAssert( C++::zPG2D (const),
    cg.numVert() == 3 && cg.numFace() == 1 && cg.vert( 1 ) == pg.vert( 1 ) && cg.faceVert( 0, 2 ) == pg.vert( 2 ) &&
    cg.closest( p2d, &cp2d ) > 1 && !cg.pointIsInside( p2d ) && zIsTiny( cg.area() - 0.5 ) && !cg.barycenter().isTol( zTOL ) );
  /* a.clone( b ) clones a to b, where the previous contents of b are released */
  zPH3D ph_dest;
  zPG2D pg_dest;
  ph_dest.alloc( 3, 1 );
  pg_dest.alloc( 4, 2 );
  zAssert( C++::zPH3D + zPG2D (clone),
    c.clone( ph_dest ) == &ph_dest && c.numVert() == 8 && ph_dest.numVert() == 8 && ph_dest.numFace() == 12 && ph_dest.vert( 0 ) != c.vert( 0 ) &&
    zIsTiny( ph_dest.volume() - 8 ) && ph.clone( &ph ) == &ph && c.numVert() == 8 &&
    cg.clone( pg_dest ) == &pg_dest && cg.numVert() == 3 && pg_dest.numVert() == 3 && pg_dest.faceVert( 0, 2 ) == pg_dest.vert( 2 ) &&
    zIsTiny( pg_dest.area() - 0.5 ) && pg.clone( &pg ) == &pg && cg.numVert() == 3 );
  /* pointers obtained from constant objects do not allow modification */
  zAssert( C++::zPH3D + zPG2D (accessors to constant components),
    ( std::is_same<decltype(c.vert(0)),const zVec3D*>::value && std::is_same<decltype(ph.vert(0)),zVec3D*>::value &&
      std::is_same<decltype(cg.face(0)),const zTri2D*>::value && std::is_same<decltype(pg.face(0)),zTri2D*>::value ) );
}

void assert_const_multishape()
{
  zMultiShape3D ms;
  zVec3D cp;
  const zVec3D p( 3, 0, 0 );

  ms.allocOpticArray( 1 );
  ms.allocShapeArray( 1 );
  zShape3DSphereCreate( ms.shape( 0 ), ZVEC3DZERO, 1, 0 );
  const zMultiShape3D &c = ms;
  zAssert( C++::zMultiShape3D (const),
    c.shapeNum() == 1 && c.opticNum() == 1 && c.textureNum() == 0 && c.shape( 0 ) == ms.shape( 0 ) && c.optic( 0 ) == ms.optic( 0 ) &&
    zIsTiny( c.closest( p, &cp ) - 2 ) && !c.pointIsInside( p ) );
}

void assert_optic()
{
  zOpticalInfo oi;
  char name[] = "red", name2[] = "blue";

  oi.create( 1, 0, 0, name );
  oi.create( 0, 0, 1, name2 ); /* the previous name is released */
  oi.setRoughness( 0.5 );
  char *ptr = zNamePtr(&oi);
  oi.create( 0, 0, 1, ptr );   /* the own name is given */
  oi.setRoughness( 0.5 );
  ptr = zNamePtr(&oi);
  zAssert( C++::zOpticalInfo (create), strcmp( zName(&oi), "blue" ) == 0 && oi.diffuse.b == 1 );

  zOpticalInfo moved( std::move( oi ) );
  zAssert( C++::zOpticalInfo (move), zNamePtr(&moved) == ptr && !zNamePtr(&oi) && moved.diffuse.r == 0 && moved.diffuse.b == 1 && moved.roughness == 0.5 );
  zAssert( C++::zOpticalInfo (copy is prohibited), ( !std::is_copy_constructible<zOpticalInfo>::value && !std::is_copy_assignable<zOpticalInfo>::value ) );

  const zOpticalInfo &c = moved;
  zOpticalInfo dest;
  dest.create( 1, 0, 0, name );
  bool result = c.clone( dest ) == &dest && zNamePtr(&dest) != ptr && strcmp( zName(&dest), "blue" ) == 0 && dest.diffuse.b == 1;
  if( c.clone( moved ) != &moved || zNamePtr(&moved) != ptr ) result = false;
  zAssert( C++::zOpticalInfo (clone), result );
  dest.blend( &c, &c, 0.5 );
  zAssert( C++::zOpticalInfo (blend), !zNamePtr(&dest) && dest.diffuse.b == 1 && zIsTiny( dest.shininess() - c.shininess() ) );
}

int main()
{
  assert_const_box_sphere();
  assert_const_poly();
  assert_const_multishape();
  assert_optic();
  return 0;
}
