/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elemxd - 2D/3D shape element.
 */

#ifndef __ZEO_ELEMXD_H__
#define __ZEO_ELEMXD_H__

/* NOTE: never include this header file in user programs. */

/* ********************************************************** */
/* commonized definition of 2D/3D line class.
 * ********************************************************** */
#define ZEO_ELEM_LINEXD_DEF_PROPERTY(XD) \
  zVec##XD *origin;   /*!< \brief original point */ \
  zVec##XD direction; /*!< \brief direction vector */

#ifdef __cplusplus
/* C++ methods common to 2D/3D line classes */
#define ZEO_ELEM_LINEXD_DEF_CLASS_METHOD(XD) \
  zLine##XD(); \
  zLine##XD *init(); \
  zLine##XD *create(const zVec##XD *point, const zVec##XD *dir); \
  zLine##XD *create(const zVec##XD *point, const zVec##XD &dir); \
  zLine##XD *createTwoPoints(const zVec##XD *point1, const zVec##XD *point2); \
  zVec##XD *point(double magnitude, zVec##XD *p) const; \
  zVec##XD point(double magnitude) const; \
  zVec##XD *projPoint(const zVec##XD *p, zVec##XD *projection) const; \
  zVec##XD *projPoint(const zVec##XD &p, zVec##XD *projection) const; \
  double distanceFromPoint(const zVec##XD *p) const; \
  double distanceFromPoint(const zVec##XD &p) const; \
  bool pointIsOn(const zVec##XD *p, double margin = zTOL) const; \
  bool pointIsOn(const zVec##XD &p, double margin = zTOL) const;
#define ZEO_ELEM_LINEXD_DEF_METHOD(XD) \
  inline zLine##XD::zLine##XD() : origin{ZVEC##XD##ZERO}, direction{*ZVEC##XD##X} {} \
  inline zLine##XD *zLine##XD::init(){ return zLine##XD##Init( this ); } \
  inline zLine##XD *zLine##XD::create(const zVec##XD *point, const zVec##XD *dir){ return zLine##XD##Create( this, point, dir ); } \
  inline zLine##XD *zLine##XD::create(const zVec##XD *point, const zVec##XD &dir){ return zLine##XD##Create( this, point, &dir ); } \
  inline zLine##XD *zLine##XD::createTwoPoints(const zVec##XD *point1, const zVec##XD *point2){ return zLine##XD##CreateTwoPoints( this, point1, point2 ); } \
  inline zVec##XD *zLine##XD::point(double magnitude, zVec##XD *p) const { return zLine##XD##Point( this, magnitude, p ); } \
  inline zVec##XD zLine##XD::point(double magnitude) const { zVec##XD p; zLine##XD##Point( this, magnitude, &p ); return p; } \
  inline zVec##XD *zLine##XD::projPoint(const zVec##XD *p, zVec##XD *projection) const { return zLine##XD##ProjPoint( this, p, projection ); } \
  inline zVec##XD *zLine##XD::projPoint(const zVec##XD &p, zVec##XD *projection) const { return zLine##XD##ProjPoint( this, &p, projection ); } \
  inline double zLine##XD::distanceFromPoint(const zVec##XD *p) const { return zLine##XD##DistFromPoint( this, p ); } \
  inline double zLine##XD::distanceFromPoint(const zVec##XD &p) const { return zLine##XD##DistFromPoint( this, &p ); } \
  inline bool zLine##XD::pointIsOn(const zVec##XD *p, double margin) const { return zLine##XD##PointIsOn( this, p, margin ); } \
  inline bool zLine##XD::pointIsOn(const zVec##XD &p, double margin) const { return zLine##XD##PointIsOn( this, &p, margin ); }
#endif /* __cplusplus */

#define zLineXDOrg(XD,line)       (line)->origin
#define zLineXDDir(XD,line)       ( &(line)->direction )
#define zLineXDSetOrg(XD,line,p)  ( zLine##XD##Org(line) = (p) )
#define zLineXDSetDir(XD,line,d)  zVec##XD##Copy( d, zLine##XD##Dir(line) )

/* initilize a 2D/3D line. */
#define ZEO_ELEM_LINEXD_INIT_PROTOTYPE(XD) \
  zLine##XD *zLine##XD##Init(zLine##XD *line)
#define ZEO_ELEM_LINEXD_INIT(XD) \
  ZEO_ELEM_LINEXD_INIT_PROTOTYPE( XD ){ \
    zLine##XD##SetOrg( line, ZVEC##XD##ZERO ); \
    zLine##XD##SetDir( line, ZVEC##XD##X ); \
    return line; \
  }

/* create a 2D/3D line. */
#define ZEO_ELEM_LINEXD_CREATE_PROTOTYPE(XD) \
  zLine##XD *zLine##XD##Create(zLine##XD *line, const zVec##XD *p, const zVec##XD *direction)
#define ZEO_ELEM_LINEXD_CREATE(XD) \
  ZEO_ELEM_LINEXD_CREATE_PROTOTYPE( XD ){ \
    if( !p || !direction ){ \
      ZRUNERROR( ZEO_ERR_ELEM_NPTR_SPECIFIED( XD ) ); \
      return NULL; \
    } \
    if( zVec##XD##IsTiny( direction ) ){ \
      ZRUNERROR( ZEO_ERR_ELEM_NPTR_SPECIFIED( XD ) ); \
      return NULL; \
    } \
    zLine##XD##SetOrg( line, (zVec##XD*)p ); \
    zVec##XD##NormalizeNC( direction, zLine##XD##Dir(line) ); \
    return line; \
  }

/* create a 2D/3D line from that passes given two points. */
#define ZEO_ELEM_LINEXD_CREATE_TWOPOINT_PROTOTYPE(XD) \
  zLine##XD *zLine##XD##CreateTwoPoints(zLine##XD *line, const zVec##XD *p1, const zVec##XD *p2)
#define ZEO_ELEM_LINEXD_CREATE_TWOPOINT(XD) \
  ZEO_ELEM_LINEXD_CREATE_TWOPOINT_PROTOTYPE( XD ){ \
    zLine##XD##SetOrg( line, (zVec##XD*)p1 ); \
    zVec##XD##Sub( p2, p1, zLine##XD##Dir(line) ); \
    zVec##XD##NormalizeDRC( zLine##XD##Dir(line), 0 ); \
    return line; \
  }

/* find a point on a 2D/3D line. */
#define ZEO_ELEM_LINEXD_POINT_PROTOTYPE(XD) \
  zVec##XD *zLine##XD##Point(const zLine##XD *line, double magnitude, zVec##XD *p)
#define ZEO_ELEM_LINEXD_POINT(XD) \
  ZEO_ELEM_LINEXD_POINT_PROTOTYPE( XD ){ \
    _zVec##XD##Cat( zLine##XD##Org(line), magnitude, zLine##XD##Dir(line), p ); \
    return p; \
  }

/* project a point onto a 2D/3D line. */
#define ZEO_ELEM_LINEXD_PROJ_POINT_PROTOTYPE(XD) \
  zVec##XD *zLine##XD##ProjPoint(const zLine##XD *line, const zVec##XD *src, zVec##XD *projection)
#define ZEO_ELEM_LINEXD_PROJ_POINT(XD) \
  ZEO_ELEM_LINEXD_PROJ_POINT_PROTOTYPE( XD ){ \
    zVec##XD v; \
    return zLine##XD##Point( line, zVec##XD##InnerProd( zLine##XD##Dir(line), zVec##XD##Sub( src, zLine##XD##Org(line), &v ) ), projection ); \
  }

/* calculate distance from a point to a 2D/3D line. */
#define ZEO_ELEM_LINEXD_DIST_FROM_POINT_PROTOTYPE(XD) \
  double zLine##XD##DistFromPoint(const zLine##XD *line, const zVec##XD *p)
#define ZEO_ELEM_LINEXD_DIST_FROM_POINT(XD) \
  ZEO_ELEM_LINEXD_DIST_FROM_POINT_PROTOTYPE( XD ){ \
    zVec##XD v; \
    zVec##XD##Sub( p, zLine##XD##Org(line), &v ); \
    return zVec##XD##OuterProdNorm( &v, zLine##XD##Dir(line) ); \
  }

/* check if a point is on a 2D/3D line. */
#define ZEO_ELEM_LINEXD_POINT_IS_ON_PROTOTYPE(XD) \
  bool zLine##XD##PointIsOn(const zLine##XD *line, const zVec##XD *p, double margin)
#define ZEO_ELEM_LINEXD_POINT_IS_ON(XD) \
  ZEO_ELEM_LINEXD_POINT_IS_ON_PROTOTYPE( XD ){ \
    return zLine##XD##DistFromPoint( line, p ) < margin; \
  }

/* relative tolerance to the rounding error to regard a triangle or a tetrahedron as degenerate */
#define ZEO_ELEM_DEGENERATE_RTOL ( 8 * DBL_EPSILON )

/* ********************************************************** */
/* commonized definition of 2D/3D edge class.
 * ********************************************************** */
#define ZEO_ELEM_EDGEXD_DEF_PROPERTY(XD) \
  zVec##XD *vert[2]; /*!< \brief two vertices */ \
  zVec##XD vec;      /*!< \brief difference vector */

#ifdef __cplusplus
/* C++ methods common to 2D/3D edge classes */
#define ZEO_ELEM_EDGEXD_DEF_CLASS_METHOD(XD) \
  zEdge##XD(); \
  zEdge##XD *init(); \
  zEdge##XD *create(const zVec##XD *vert1, const zVec##XD *vert2); \
  zVec##XD *calcVec(); \
  double len() const; \
  double dir(zVec##XD *_dir) const; \
  zVec##XD dir() const; \
  zVec##XD *contigVert(const zVec##XD *point, double *distance = NULL) const; \
  zVec##XD *contigVert(const zVec##XD &point, double *distance = NULL) const; \
  double closest(const zVec##XD *point, zVec##XD *closestpoint) const; \
  double closest(const zVec##XD &point, zVec##XD *closestpoint) const; \
  double distanceFromPoint(const zVec##XD *point) const; \
  double distanceFromPoint(const zVec##XD &point) const; \
  bool pointIsOn(const zVec##XD *point, double margin = zTOL) const; \
  bool pointIsOn(const zVec##XD &point, double margin = zTOL) const; \
  void fprint(FILE *fp = stdout) const;
#define ZEO_ELEM_EDGEXD_DEF_METHOD(XD) \
  inline zEdge##XD::zEdge##XD() : vert{ZVEC##XD##ZERO,ZVEC##XD##ZERO} {} \
  inline zEdge##XD *zEdge##XD::init(){ return zEdge##XD##Init( this ); } \
  inline zEdge##XD *zEdge##XD::create(const zVec##XD *vert1, const zVec##XD *vert2){ return zEdge##XD##Create( this, vert1, vert2 ); } \
  inline zVec##XD *zEdge##XD::calcVec(){ return zEdge##XD##CalcVec( this ); } \
  inline double zEdge##XD::len() const { return zEdge##XD##Len( this ); } \
  inline double zEdge##XD::dir(zVec##XD *_dir) const { return zEdge##XD##Dir( this, _dir ); } \
  inline zVec##XD zEdge##XD::dir() const { zVec##XD _dir; zEdge##XD##Dir( this, &_dir ); return _dir; } \
  inline zVec##XD *zEdge##XD::contigVert(const zVec##XD *point, double *distance) const { return zEdge##XD##ContigVert( this, point, distance ); } \
  inline zVec##XD *zEdge##XD::contigVert(const zVec##XD &point, double *distance) const { return zEdge##XD##ContigVert( this, &point, distance ); } \
  inline double zEdge##XD::closest(const zVec##XD *point, zVec##XD *closestpoint) const { return zEdge##XD##Closest( this, point, closestpoint ); } \
  inline double zEdge##XD::closest(const zVec##XD &point, zVec##XD *closestpoint) const { return zEdge##XD##Closest( this, &point, closestpoint ); } \
  inline double zEdge##XD::distanceFromPoint(const zVec##XD *point) const { return zEdge##XD##DistFromPoint( this, point ); } \
  inline double zEdge##XD::distanceFromPoint(const zVec##XD &point) const { return zEdge##XD##DistFromPoint( this, &point ); } \
  inline bool zEdge##XD::pointIsOn(const zVec##XD *point, double margin) const { return zEdge##XD##PointIsOn( this, point, margin ); } \
  inline bool zEdge##XD::pointIsOn(const zVec##XD &point, double margin) const { return zEdge##XD##PointIsOn( this, &point, margin ); } \
  inline void zEdge##XD::fprint(FILE *fp) const { zEdge##XD##FPrint( fp, this ); }
#endif /* __cplusplus */

#define zEdgeXDVert(XD,edge,i)        (edge)->vert[(i)]
#define zEdgeXDVec(XD,edge)           ( &(edge)->vec )

#define zEdgeXDSetVert(XD,edge,i,ptr) ( (edge)->vert[(i)] = (ptr) )
#define zEdgeXDSetVec(XD,edge,vec)    zVec##XD##Copy( vec, zEdge##XD##Vec(edge) )

/* initialize a 2D/3D edge. */
#define ZEO_ELEM_EDGEXD_INIT_PROTOTYPE(XD) \
  zEdge##XD *zEdge##XD##Init(zEdge##XD *edge)
#define ZEO_ELEM_EDGEXD_INIT(XD) \
  ZEO_ELEM_EDGEXD_INIT_PROTOTYPE( XD ){ \
    zEdge##XD##SetVert( edge, 0, ZVEC##XD##ZERO ); \
    zEdge##XD##SetVert( edge, 1, ZVEC##XD##ZERO ); \
    zEdge##XD##SetVec( edge, ZVEC##XD##ZERO ); \
    return edge; \
  }

/* create a 2D/3D edge from two endpoints. */
#define ZEO_ELEM_EDGEXD_CREATE_PROTOTYPE(XD) \
  zEdge##XD *zEdge##XD##Create(zEdge##XD *edge, const zVec##XD *v1, const zVec##XD *v2)
#define ZEO_ELEM_EDGEXD_CREATE(XD) \
  ZEO_ELEM_EDGEXD_CREATE_PROTOTYPE( XD ){ \
    zEdge##XD##SetVert( edge, 0, (zVec##XD*)v1 ); \
    zEdge##XD##SetVert( edge, 1, (zVec##XD*)v2 ); \
    zEdge##XD##CalcVec( edge ); \
    return edge; \
  }

/* calculate the difference vector of a 2D/3D edge. */
#define ZEO_ELEM_EDGEXD_CALC_VEC_PROTOTYPE(XD) \
  zVec##XD *zEdge##XD##CalcVec(zEdge##XD *edge)
#define ZEO_ELEM_EDGEXD_CALC_VEC(XD) \
  ZEO_ELEM_EDGEXD_CALC_VEC_PROTOTYPE( XD ){ \
    return zVec##XD##Sub( zEdge##XD##Vert(edge,1), zEdge##XD##Vert(edge,0), zEdge##XD##Vec(edge) ); \
  }

/* length of a 2D/3D edge. */
#define ZEO_ELEM_EDGEXD_LEN(XD,edge)     zVec##XD##Norm( zEdge##XD##Vec(edge) )

/* find the direction vector of a 2D/3D edge. */
#define ZEO_ELEM_EDGEXD_DIR(XD,edge,dir) zVec##XD##Normalize( zEdge##XD##Vec(edge), 0, dir )

#define ZEO_ELEM_EDGEXD_CONTIG_VERT_PROTOTYPE(XD) \
  zVec##XD *zEdge##XD##ContigVert(const zEdge##XD *edge, const zVec##XD *point, double *distance)
#define ZEO_ELEM_EDGEXD_CONTIG_VERT(XD) \
  ZEO_ELEM_EDGEXD_CONTIG_VERT_PROTOTYPE( XD ){ \
    double d0, d1, _distance; \
    if( !distance ) distance = &_distance; \
    d0 = zVec##XD##SqrDist( point, zEdge##XD##Vert(edge,0) ); \
    d1 = zVec##XD##SqrDist( point, zEdge##XD##Vert(edge,1) ); \
    if( d0 <= d1 ){ \
      if( distance ) *distance = sqrt( d0 ); \
      return zEdge##XD##Vert(edge,0); \
    } else{ \
      if( distance ) *distance = sqrt( d1 ); \
      return zEdge##XD##Vert(edge,1); \
    } \
  }

#define ZEO_ELEM_EDGEXD_CLOSEST_FROM_ORIGIN_PROTOTYPE(XD) \
  double zEdge##XD##ClosestFromOrigin(const zVec##XD *vert0, const zVec##XD *vert1, double *s0, double *s1, zVec##XD *closestpoint)
/* The coefficients are computed from the difference vector of the vertices, since the difference of the
 * products of the vertices would be lost by the cancellation for a short edge. If the two vertices are
 * coincident, the closest point is the vertex. */
#define ZEO_ELEM_EDGEXD_CLOSEST_FROM_ORIGIN(XD) \
  ZEO_ELEM_EDGEXD_CLOSEST_FROM_ORIGIN_PROTOTYPE( XD ){ \
    zVec##XD e; \
    double u0, u1; \
    zVec##XD##Sub( vert1, vert0, &e ); \
    u0 = zVec##XD##InnerProd( vert1, &e ); \
    u1 =-zVec##XD##InnerProd( vert0, &e ); \
    if( u1 <= 0 ){ \
      *s0 = 1; *s1 = 0; \
      zVec##XD##Copy( vert0, closestpoint ); \
    } else \
    if( u0 <= 0 ){ \
      *s0 = 0; *s1 = 1; \
      zVec##XD##Copy( vert1, closestpoint ); \
    } else{ \
      *s0 = u0 / ( u0 + u1 ); \
      *s1 = u1 / ( u0 + u1 ); \
      zVec##XD##Mul( vert0, *s0, closestpoint ); \
      zVec##XD##CatDRC( closestpoint, *s1, vert1 ); \
    } \
    return zVec##XD##Norm( closestpoint ); \
  }

#define ZEO_ELEM_EDGEXD_CLOSEST_PROTOTYPE(XD) \
  double zEdge##XD##Closest(const zEdge##XD *edge, const zVec##XD *point, zVec##XD *closestpoint)
#define ZEO_ELEM_EDGEXD_CLOSEST(XD) \
  ZEO_ELEM_EDGEXD_CLOSEST_PROTOTYPE( XD ){ \
    zVec##XD v0, v1; \
    double dist; \
    double s0, s1; \
    zVec##XD##Sub( zEdge##XD##Vert(edge,0), point, &v0 ); \
    zVec##XD##Sub( zEdge##XD##Vert(edge,1), point, &v1 ); \
    dist = zEdge##XD##ClosestFromOrigin( &v0, &v1, &s0, &s1, closestpoint ); \
    zVec##XD##AddDRC( closestpoint, point ); \
    return dist; \
  }

#define ZEO_ELEM_EDGEXD_DIST_FROM_POINT_PROTOTYPE(XD) \
  double zEdge##XD##DistFromPoint(const zEdge##XD *edge, const zVec##XD *point)
#define ZEO_ELEM_EDGEXD_DIST_FROM_POINT(XD) \
  ZEO_ELEM_EDGEXD_DIST_FROM_POINT_PROTOTYPE( XD ){ \
    zVec##XD cp; \
    return zEdge##XD##Closest( edge, point, &cp ); \
  }

#define ZEO_ELEM_EDGEXD_POINT_IS_ON_PROTOTYPE(XD) \
  bool zEdge##XD##PointIsOn(const zEdge##XD *edge, const zVec##XD *point, double margin)
#define ZEO_ELEM_EDGEXD_POINT_IS_ON(XD) \
  ZEO_ELEM_EDGEXD_POINT_IS_ON_PROTOTYPE( XD ){ \
    return zEdge##XD##DistFromPoint( edge, point ) < margin; \
  }

#define ZEO_ELEM_EDGEXD_FPRINT_PROTOTYPE(XD) \
  void zEdge##XD##FPrint(FILE *fp, const zEdge##XD *edge)
#define ZEO_ELEM_EDGEXD_FPRINT(XD) \
  ZEO_ELEM_EDGEXD_FPRINT_PROTOTYPE( XD ){ \
    if( !edge ) \
      fprintf( fp, "(null edge)\n" ); \
    else{ \
      fprintf( fp, "vert: 0 " ); \
      zVec##XD##FPrint( fp, zEdge##XD##Vert(edge,0) ); \
      fprintf( fp, "vert: 1 " ); \
      zVec##XD##FPrint( fp, zEdge##XD##Vert(edge,1) ); \
      fprintf( fp, "vec: " ); \
      zVec##XD##FPrint( fp, zEdge##XD##Vec(edge) ); \
    } \
  }

/* ********************************************************** */
/* commonized definition of 2D/3D triangle class.
 * ********************************************************** */
#ifdef __cplusplus
/* C++ methods common to 2D/3D triangle classes */
#define ZEO_ELEM_TRIXD_DEF_CLASS_METHOD(XD) \
  zTri##XD *init(); \
  zTri##XD *create(const zVec##XD *vert1, const zVec##XD *vert2, const zVec##XD *vert3); \
  zVec##XD *vert(int i) const; \
  zVec##XD *vertNext(int i) const; \
  double area() const; \
  zVec##XD *barycenter(zVec##XD *center) const; \
  zVec##XD barycenter() const; \
  zVec##XD *circumcenter(zVec##XD *center) const; \
  zVec##XD circumcenter() const; \
  zVec##XD *incenter(zVec##XD *center) const; \
  zVec##XD incenter() const; \
  zVec##XD *orthocenter(zVec##XD *center) const; \
  zVec##XD orthocenter() const; \
  zVec##XD *contigVert(const zVec##XD *point, double *distance = NULL) const; \
  zVec##XD *contigVert(const zVec##XD &point, double *distance = NULL) const; \
  double closest(const zVec##XD *point, zVec##XD *closestpoint) const; \
  double closest(const zVec##XD &point, zVec##XD *closestpoint) const; \
  double distanceFromPoint(const zVec##XD *point) const; \
  double distanceFromPoint(const zVec##XD &point) const; \
  double signedDistanceFromPoint(const zVec##XD *point) const; \
  double signedDistanceFromPoint(const zVec##XD &point) const; \
  bool pointIsInside(const zVec##XD *point, double margin = zTOL) const; \
  bool pointIsInside(const zVec##XD &point, double margin = zTOL) const; \
  void fprint(FILE *fp = stdout) const;
#define ZEO_ELEM_TRIXD_DEF_METHOD(XD) \
  inline zTri##XD *zTri##XD::init(){ return zTri##XD##Init( this ); } \
  inline zTri##XD *zTri##XD::create(const zVec##XD *vert1, const zVec##XD *vert2, const zVec##XD *vert3){ return zTri##XD##Create( this, vert1, vert2, vert3 ); } \
  inline zVec##XD *zTri##XD::vert(int i) const { return zTri##XD##Vert( this, i ); } \
  inline zVec##XD *zTri##XD::vertNext(int i) const { return zTri##XD##VertNext( this, i ); } \
  inline double zTri##XD::area() const { return zTri##XD##Area( this ); } \
  inline zVec##XD *zTri##XD::barycenter(zVec##XD *center) const { return zTri##XD##Barycenter( this, center ); } \
  inline zVec##XD zTri##XD::barycenter() const { zVec##XD center; zTri##XD##Barycenter( this, &center ); return center; } \
  inline zVec##XD *zTri##XD::circumcenter(zVec##XD *center) const { return zTri##XD##Circumcenter( this, center ); } \
  inline zVec##XD zTri##XD::circumcenter() const { zVec##XD center; zTri##XD##Circumcenter( this, &center ); return center; } \
  inline zVec##XD *zTri##XD::incenter(zVec##XD *center) const { return zTri##XD##Incenter( this, center ); } \
  inline zVec##XD zTri##XD::incenter() const { zVec##XD center; zTri##XD##Incenter( this, &center ); return center; } \
  inline zVec##XD *zTri##XD::orthocenter(zVec##XD *center) const { return zTri##XD##Orthocenter( this, center ); } \
  inline zVec##XD zTri##XD::orthocenter() const { zVec##XD center; zTri##XD##Orthocenter( this, &center ); return center; } \
  inline zVec##XD *zTri##XD::contigVert(const zVec##XD *point, double *distance) const { return zTri##XD##ContigVert( this, point, distance ); } \
  inline zVec##XD *zTri##XD::contigVert(const zVec##XD &point, double *distance) const { return zTri##XD##ContigVert( this, &point, distance ); } \
  inline double zTri##XD::closest(const zVec##XD *point, zVec##XD *closestpoint) const { return zTri##XD##Closest( this, point, closestpoint ); } \
  inline double zTri##XD::closest(const zVec##XD &point, zVec##XD *closestpoint) const { return zTri##XD##Closest( this, &point, closestpoint ); } \
  inline double zTri##XD::distanceFromPoint(const zVec##XD *point) const { return zTri##XD##DistFromPoint( this, point ); } \
  inline double zTri##XD::distanceFromPoint(const zVec##XD &point) const { return zTri##XD##DistFromPoint( this, &point ); } \
  inline double zTri##XD::signedDistanceFromPoint(const zVec##XD *point) const { return zTri##XD##SignedDistFromPoint( this, point ); } \
  inline double zTri##XD::signedDistanceFromPoint(const zVec##XD &point) const { return zTri##XD##SignedDistFromPoint( this, &point ); } \
  inline bool zTri##XD::pointIsInside(const zVec##XD *point, double margin) const { return zTri##XD##PointIsInside( this, point, margin ); } \
  inline bool zTri##XD::pointIsInside(const zVec##XD &point, double margin) const { return zTri##XD##PointIsInside( this, &point, margin ); } \
  inline void zTri##XD::fprint(FILE *fp) const { zTri##XD##FPrint( fp, this ); }
#endif /* __cplusplus */

#define ZEO_ELEM_TRIXD_BARYCENTER_PROTOTYPE(XD) \
  zVec##XD *zTri##XD##Barycenter(const zTri##XD *tri, zVec##XD *c)
#define ZEO_ELEM_TRIXD_BARYCENTER(XD) \
  ZEO_ELEM_TRIXD_BARYCENTER_PROTOTYPE( XD ){ \
    zVec##XD##Add( zTri##XD##Vert(tri,0), zTri##XD##Vert(tri,1), c ); \
    zVec##XD##AddDRC( c, zTri##XD##Vert(tri,2) ); \
    return zVec##XD##DivDRC( c, 3 ); \
  }

#define ZEO_ELEM_TRIXD_CIRCUMCENTER_PROTOTYPE(XD) \
  zVec##XD *zTri##XD##Circumcenter(const zTri##XD *tri, zVec##XD *c)
/* _zTri##XD##CircumcenterRel() has to be defined for each dimension in advance. */
#define ZEO_ELEM_TRIXD_CIRCUMCENTER(XD) \
  ZEO_ELEM_TRIXD_CIRCUMCENTER_PROTOTYPE( XD ){ \
    zVec##XD u, w, oa; \
    int a; \
    if( ( a = _zTri##XD##CircumcenterRel( tri, &u, &w, &oa ) ) < 0 ){ \
      ZRUNERROR( ZEO_ERR_ELEM_DEG_TRI ); \
      return NULL; \
    } \
    return zVec##XD##Add( zTri##XD##Vert(tri,a), &oa, c ); \
  }

#define ZEO_ELEM_TRIXD_INCENTER_PROTOTYPE(XD) \
  zVec##XD *zTri##XD##Incenter(const zTri##XD *tri, zVec##XD *c)
#define ZEO_ELEM_TRIXD_INCENTER(XD) \
  ZEO_ELEM_TRIXD_INCENTER_PROTOTYPE( XD ){ \
    double s[3]; \
    s[0] = zVec##XD##Dist( zTri##XD##Vert(tri,1), zTri##XD##Vert(tri,2) ); \
    s[1] = zVec##XD##Dist( zTri##XD##Vert(tri,2), zTri##XD##Vert(tri,0) ); \
    s[2] = zVec##XD##Dist( zTri##XD##Vert(tri,0), zTri##XD##Vert(tri,1) ); \
    _zTri##XD##WeightedCenter( tri, s[0], s[1], s[2], c ); \
    return c; \
  }

#define ZEO_ELEM_TRIXD_ORTHOCENTER_PROTOTYPE(XD) \
  zVec##XD *zTri##XD##Orthocenter(const zTri##XD *tri, zVec##XD *c)
/* the orthocenter H is computed from the circumcenter O by the relation H = A + B + C - 2 O,
 * where the vertex A is the origin of the edge vectors u = B - A and w = C - A. */
#define ZEO_ELEM_TRIXD_ORTHOCENTER(XD) \
  ZEO_ELEM_TRIXD_ORTHOCENTER_PROTOTYPE( XD ){ \
    zVec##XD u, w, oa; \
    int a; \
    if( ( a = _zTri##XD##CircumcenterRel( tri, &u, &w, &oa ) ) < 0 ){ \
      ZRUNERROR( ZEO_ERR_ELEM_DEG_TRI ); \
      return NULL; \
    } \
    zVec##XD##AddDRC( &u, &w ); \
    zVec##XD##CatDRC( &u, -2, &oa ); \
    return zVec##XD##Add( zTri##XD##Vert(tri,a), &u, c ); \
  }

#define ZEO_ELEM_TRIXD_CONTIG_VERT_PROTOTYPE(XD) \
  zVec##XD *zTri##XD##ContigVert(const zTri##XD *tri, const zVec##XD *p, double *d)
#define ZEO_ELEM_TRIXD_CONTIG_VERT(XD) \
  ZEO_ELEM_TRIXD_CONTIG_VERT_PROTOTYPE( XD ){ \
    double d0, d1, d2; \
    d0 = zVec##XD##SqrDist( p, zTri##XD##Vert(tri,0) ); \
    d1 = zVec##XD##SqrDist( p, zTri##XD##Vert(tri,1) ); \
    d2 = zVec##XD##SqrDist( p, zTri##XD##Vert(tri,2) ); \
    if( d0 <= d1 ){ \
      if( d0 <= d2 ){ \
        if( d ) *d = sqrt( d0 ); \
        return zTri##XD##Vert(tri,0); \
      }{ \
        if( d ) *d = sqrt( d2 ); \
        return zTri##XD##Vert(tri,2); \
      } \
    }{ \
      if( d1 <= d2 ){ \
        if( d ) *d = sqrt( d1 ); \
        return zTri##XD##Vert(tri,1); \
      }{ \
        if( d ) *d = sqrt( d2 ); \
        return zTri##XD##Vert(tri,2); \
      } \
    } \
  }

#define ZEO_ELEM_TRIXD_DIST_FROM_POINT_PROTOTYPE(XD) \
  double zTri##XD##DistFromPoint(const zTri##XD *tri, const zVec##XD *point)
#define ZEO_ELEM_TRIXD_DIST_FROM_POINT(XD) \
  ZEO_ELEM_TRIXD_DIST_FROM_POINT_PROTOTYPE( XD ){ \
    zVec##XD cp; \
    return zTri##XD##Closest( tri, point, &cp ); \
  }

#define ZEO_ELEM_TRIXD_POINT_IS_INSIDE_PROTOTYPE(XD) \
  bool zTri##XD##PointIsInside(const zTri##XD *tri, const zVec##XD *point, double margin)

/* ********************************************************** */
/* commonized definition of 2D ellipse and 3D ellipsoid.
 * ********************************************************** */

/* the closest point on the boundary of an axis-aligned ellipse (dim=2) or ellipsoid (dim=3), the
 * center of which is at the origin and the radii of which along the axes are r, to a point y. The signed
 * distance from y, which is negative if y is inside, is returned.
 * The closest point x satisfies x_i = r_i^2 y_i / ( t + r_i^2 ) for a Lagrange multiplier t, which is
 * the root of S(t) = 1 in t > -rmin^2, where S(t) = sum_i ( r_i y_i / ( t + r_i^2 ) )^2 and rmin is
 * the minimum radius. The root is non-negative if y is outside, and non-positive if y is inside.
 * The Newton method is applied to psi(t) = S(t)^(-1/2) - 1, which is exactly linear if only one term
 * of S(t) remains. Since S(t)^(-1/2) is a weighted power mean of t + r_i^2 of the order -2 except a
 * constant factor, psi(t) is increasing and concave in t > -rmin^2. Hence, the iteration from a lower
 * bound of the root monotonically converges to the root without overshooting. A lower bound is
 * max_i( r_i |y_i| - r_i^2 ), since every term of S(t) is not larger than one at the root, and it is
 * replaced by zero if y is outside.
 * The root can be very close to -rmin^2 if y is inside and y_i of the minimum radius is tiny. In order
 * to avoid the cancellation, s = t + rmin^2 is used as the variable instead of t, and t + r_i^2 is
 * computed as s + ( r_i^2 - rmin^2 ).
 * If y_i = 0 for every i of the minimum radius, S(t) may be less than one at t = -rmin^2. In this
 * case, the closest point is at t = -rmin^2, where x_i of the minimum radius is determined so that x
 * is on the boundary.
 * If a radius is zero, the ellipse or the ellipsoid is flat and does not have the inside. x_i of the zero
 * radius is zero, and y_i does not appear in S(t). The signed distance is never negative, and is zero for a
 * point on it. A radius is regarded as zero if the square of it underflows. */
#define ZEO_ELEM_ELLIPSXD_SIGNED_CLOSEST(dim) \
static double _zEllips##dim##DSignedClosest(const double r[], const zVec##dim##D *y, zVec##dim##D *x) \
{ \
  double s, ds, d, u, sum, dsum, q, rmin2, a[dim], z[dim]; \
  int i, imin, iter; \
\
  for( q=0, rmin2=HUGE_VAL, imin=0, i=0; i<dim; i++ ){ \
    if( r[i] * r[i] == 0 ){ /* flat */ \
      z[i] = 0; \
      q = HUGE_VAL; \
    } else{ \
      z[i] = y->e[i]; \
      q += zSqr( z[i] / r[i] ); \
    } \
    if( r[i] * r[i] < rmin2 ) rmin2 = r[imin = i] * r[i]; \
  } \
  for( i=0; i<dim; i++ ) /* t + r_i^2 = s + a_i */ \
    a[i] = i == imin ? 0 : r[i] * r[i] - rmin2; \
  for( s=0, i=0; i<dim; i++ ) \
    if( z[i] != 0 && ( d = r[i] * fabs( z[i] ) - a[i] ) > s ) s = d; \
  if( q > 1 && s < rmin2 ) s = rmin2; /* outside */ \
  for( iter=0; iter<ZM_MAX_ITER_NUM; iter++ ){ \
    for( sum=dsum=0, i=0; i<dim; i++ ){ \
      if( z[i] == 0 ) continue; \
      d = s + a[i]; \
      u = r[i] * z[i] / d; \
      sum += ( u *= u ); \
      dsum += u / d; \
    } \
    if( sum <= 1 ) break; \
    /* psi = sum^(-1/2) - 1 and psi' = sum^(-3/2) dsum, where dsum = -S'(t)/2. */ \
    ds = sum * ( sqrt( sum ) - 1 ) / dsum; \
    if( s + ds == s ) break; \
    s += ds; \
  } \
  for( sum=0, i=0; i<dim; i++ ){ \
    x->e[i] = z[i] == 0 || s + a[i] == r[i] * r[i] ? z[i] : r[i] * r[i] * z[i] / ( s + a[i] ); \
    if( i != imin && r[i] * r[i] != 0 ) sum += zSqr( x->e[i] / r[i] ); \
  } \
  if( s == 0 && z[imin] == 0 ) /* the degenerate case */ \
    x->e[imin] = sum < 1 ? sqrt( rmin2 * ( 1 - sum ) ) : 0; \
  d = zVec##dim##DDist( y, x ); \
  return q < 1 ? -d : d; \
}

/* check if the signed distance from a point y to an axis-aligned ellipse (dim=2) or ellipsoid
 * (dim=3) with radii r is less than a margin. The exact distance is computed only if y is between
 * two ellipsoids that bound the offset (margin>0) or the inner parallel body (margin<0) of the
 * original ellipsoid E. For a positive margin m, E enlarged along the axes by m is inside of the
 * offset, and E scaled by 1+m/rmin includes it, where rmin is the minimum radius. For a negative
 * margin -d, E scaled by 1-d/rmin is inside of the inner parallel body, and E shrunk along the axes by
 * d includes it. These follow from the triangle inequality of the support functions.
 * If a radius is zero, the signed distance is never negative.
 * ZEO_ELEM_ELLIPSXD_SIGNED_CLOSEST(dim) is required. */
#define ZEO_ELEM_ELLIPSXD_IS_INSIDE(dim) \
static bool _zEllips##dim##DIsInside(const double r[], const zVec##dim##D *y, double margin) \
{ \
  zVec##dim##D x; \
  double q, qm, rmin; \
  int i; \
\
  for( q=qm=0, rmin=HUGE_VAL, i=0; i<dim; i++ ){ \
    q += zSqr( y->e[i] / r[i] ); \
    if( r[i] < rmin ) rmin = r[i]; \
  } \
  if( rmin * rmin == 0 ) /* flat */ \
    return margin > 0 && _zEllips##dim##DSignedClosest( r, y, &x ) < margin; \
  if( margin > 0 ){ \
    if( q <= 1 ) return true; \
    if( q >= zSqr( 1 + margin / rmin ) ) return false; \
    for( i=0; i<dim; i++ ) qm += zSqr( y->e[i] / ( r[i] + margin ) ); \
    if( qm < 1 ) return true; \
  } else{ \
    if( q >= 1 ) return false; \
    if( margin == 0 ) return true; \
    if( rmin + margin <= 0 ) return false; /* no inner parallel body */ \
    if( q < zSqr( 1 + margin / rmin ) ) return true; \
    for( i=0; i<dim; i++ ) qm += zSqr( y->e[i] / ( r[i] + margin ) ); \
    if( qm >= 1 ) return false; \
  } \
  return _zEllips##dim##DSignedClosest( r, y, &x ) < margin; \
}

#endif /* __ZEO_ELEMXD_H__ */
