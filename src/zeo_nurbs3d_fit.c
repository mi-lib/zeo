/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d_fit - fitting of NURBS curve / surface.
 */

#include <zeo/zeo_bv2d.h>
#include <zeo/zeo_nurbs3d_fit.h>

/* check if a NURBS is empty. */
static bool _zNURBS3DFitIsEmpty(const zNURBS3D *nurbs)
{
  if( nurbs->param[0].knot && nurbs->param[1].knot && zArray2Buf(&nurbs->cpnet) ) return false;
  ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
  return true;
}

/* assign parameters along an axis to points on a grid based on the chord length summed up over the grid.
 * num and step are the number of points and the distance between adjacent points in the array along the
 * axis, and num_cross and step_cross are those across the axis. */
static void _zNURBS3DChordLengthParamAxis(const zNURBS3D *nurbs, zAxis axis, const zVec3DArray *point, int num, int step, int num_cross, int step_cross, zVec2DArray *param)
{
  int i, j, k;
  double s = 0, ts, te, t;

  ts = zNURBS3DKnotS(nurbs,axis);
  te = zNURBS3DKnotE(nurbs,axis);
  zArrayElemNC(param,0)->e[axis] = 0;
  for( i=1; i<num; i++ ){
    for( j=0; j<num_cross; j++ ){
      k = i * step + j * step_cross;
      s += zVec3DDist( zArrayElemNC(point,k-step), zArrayElemNC(point,k) );
    }
    zArrayElemNC(param,i*step)->e[axis] = s;
  }
  for( i=0; i<num; i++ ){
    if( i == 0 ) t = ts; else
    if( i == num - 1 ) t = te; else{
      t = s == 0 ? (double)i / ( num - 1 ) : zArrayElemNC(param,i*step)->e[axis] / s;
      t = zLimit( ts + ( te - ts ) * t, ts, te );
    }
    for( j=0; j<num_cross; j++ )
      zArrayElemNC(param,i*step+j*step_cross)->e[axis] = t;
  }
}

/* parameters on a NURBS curve / surface proportional to the chord length of points on a grid. */
zVec2DArray *zNURBS3DChordLengthParam(const zNURBS3D *nurbs, const zVec3DArray *point, int num1, int num2, zVec2DArray *param)
{
  if( _zNURBS3DFitIsEmpty( nurbs ) ) return NULL;
  if( num1 < 1 || num2 < 1 || zArraySize(point) / num1 != num2 || zArraySize(point) % num1 != 0 ||
      zArraySize(param) != zArraySize(point) ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_SIZEMISMATCH );
    return NULL;
  }
  _zNURBS3DChordLengthParamAxis( nurbs, zX, point, num1, num2, num2, 1, param );
  _zNURBS3DChordLengthParamAxis( nurbs, zY, point, num2, 1, num1, num2, param );
  return param;
}

/* B-spline parameter along an axis of a fitter. A curve has it only along the second axis. */
static zBSplineParam *_zNURBS3DFitParam(zNURBSFitter *fitter, int axis)
{
  return &fitter->param[axis-2+fitter->param_num];
}

/* check if the control points at an end of an axis (side = 0 for the start and 1 for the end) are on the
 * edge of a NURBS. */
static bool _zNURBS3DFitEdgeIsClamped(zNURBSFitter *fitter, int axis, int side)
{
  zBSplineParam *param;

  param = _zNURBS3DFitParam( fitter, axis );
  if( side == 0 ?
      zBSplineParamKnot(param,0) == zBSplineParamKnotS(param) :
      zBSplineParamKnot(param,zBSplineParamKnotNum(param)-1) == zBSplineParamKnotE(param) ) return true;
  ZRUNERROR( ZEO_ERR_NURBS_FIT_UNCLAMPED );
  return false;
}

/* find a point at a corner of a NURBS. An axis with only one control point is ignored. */
static const zVec3D *_zNURBS3DFitFindCorner(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param, const int side[])
{
  int i, k;
  double t[2];

  for( i=0; i<2; i++ )
    t[i] = side[i] == 0 ? zNURBS3DKnotS(nurbs,i) : zNURBS3DKnotE(nurbs,i);
  for( k=0; k<zArraySize(point); k++ ){
    for( i=0; i<2; i++ )
      if( zNURBS3DCPNum(nurbs,i) > 1 && zArrayElemNC(param,k)->e[i] != t[i] ) break;
    if( i == 2 ) return zArrayElemNC(point,k);
  }
  ZRUNERROR( ZEO_ERR_NURBS_FIT_NOCORNER );
  return NULL;
}

/* fix control points at the corners of a NURBS on the corresponding points. */
static bool _zNURBS3DFitFixCorner(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param, zNURBSFitter *fitter)
{
  int i, k, side[2];
  const zVec3D *p;

  for( i=0; i<2; i++ )
    if( zNURBS3DCPNum(nurbs,i) > 1 &&
        ( !_zNURBS3DFitEdgeIsClamped( fitter, i, 0 ) || !_zNURBS3DFitEdgeIsClamped( fitter, i, 1 ) ) ) return false;
  for( side[0]=0; side[0]<zMin(zNURBS3DCPNum(nurbs,0),2); side[0]++ )
    for( side[1]=0; side[1]<zMin(zNURBS3DCPNum(nurbs,1),2); side[1]++ ){
      if( !( p = _zNURBS3DFitFindCorner( nurbs, point, param, side ) ) ) return false;
      k = side[0] * ( zNURBS3DCPNum(nurbs,0) - 1 ) * zNURBS3DCPNum(nurbs,1) + side[1] * ( zNURBS3DCPNum(nurbs,1) - 1 );
      zRawVecCopy( p->e, zNURBSFitterCP(fitter,k), 3 );
      fitter->cp_is_fixed[k] = true;
    }
  return true;
}

/* fix control points and weights on the edges of a NURBS at the current values. An axis with only one
 * control point is ignored. */
static bool _zNURBS3DFitFixEdge(const zNURBS3D *nurbs, int flag, zNURBSFitter *fitter)
{
  static const int edge[2][2] = {
    { ZEO_NURBS3D_FIT_FIX_EDGE_US, ZEO_NURBS3D_FIT_FIX_EDGE_UE },
    { ZEO_NURBS3D_FIT_FIX_EDGE_VS, ZEO_NURBS3D_FIT_FIX_EDGE_VE },
  };
  int axis, side, index[2], k;

  for( axis=0; axis<2; axis++ )
    for( side=0; side<2; side++ ){
      if( !( flag & edge[axis][side] ) || zNURBS3DCPNum(nurbs,axis) == 1 ) continue;
      if( !_zNURBS3DFitEdgeIsClamped( fitter, axis, side ) ) return false;
      index[axis] = side * ( zNURBS3DCPNum(nurbs,axis) - 1 );
      for( index[1-axis]=0; index[1-axis]<zNURBS3DCPNum(nurbs,1-axis); index[1-axis]++ ){
        k = index[0] * zNURBS3DCPNum(nurbs,1) + index[1];
        zRawVecCopy( zNURBS3DCP(nurbs,index[0],index[1])->e, zNURBSFitterCP(fitter,k), 3 );
        fitter->cp_is_fixed[k] = fitter->weight_is_fixed[k] = true;
      }
    }
  return true;
}

/* set knots of a fitter along an axis at even intervals including those out of the range, which is kept. */
static void _zNURBS3DFitSetPeriodicKnot(zNURBSFitter *fitter, int axis)
{
  zBSplineParam *param;
  double ts, te;
  int i, n;

  param = _zNURBS3DFitParam( fitter, axis );
  ts = zBSplineParamKnotS(param);
  te = zBSplineParamKnotE(param);
  n = zBSplineParamCPNum(param) - param->order;
  for( i=0; i<zBSplineParamKnotNum(param); i++ )
    zBSplineParamSetKnot( param, i, ts + ( te - ts ) * ( i - param->order ) / n );
  zBSplineParamSetKnot( param, param->order, ts ); /* to be exact */
  zBSplineParamSetKnot( param, param->order+n, te );
}

/* make control points at the both ends of axes coincide. An axis with only one control point is ignored. */
static bool _zNURBS3DFitClose(const zNURBS3D *nurbs, int flag, zNURBSFitter *fitter)
{
  static const int flag_close[] = { ZEO_NURBS3D_FIT_CLOSE_U, ZEO_NURBS3D_FIT_CLOSE_V };
  static const int flag_join[] = { ZEO_NURBS3D_FIT_JOIN_U, ZEO_NURBS3D_FIT_JOIN_V };
  int axis, i, j, k, n[2]; /* n: number of independent control points along each axis */

  for( axis=0; axis<2; axis++ ){
    n[axis] = zNURBS3DCPNum(nurbs,axis);
    if( n[axis] == 1 ) continue;
    if( flag & flag_close[axis] ){
      if( flag & ZM_NURBS_FIT_KNOT ){
        ZRUNERROR( ZEO_ERR_NURBS_FIT_CLOSED_KNOT );
        return false;
      }
      _zNURBS3DFitSetPeriodicKnot( fitter, axis );
      n[axis] -= zNURBS3DOrder(nurbs,axis);
    } else
    if( flag & flag_join[axis] ){
      if( !_zNURBS3DFitEdgeIsClamped( fitter, axis, 0 ) || !_zNURBS3DFitEdgeIsClamped( fitter, axis, 1 ) ) return false;
      n[axis]--;
    }
  }
  for( k=0, i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++, k++ )
      fitter->cp_same[k] = ( i % n[0] ) * zNURBS3DCPNum(nurbs,1) + j % n[1];
  return true;
}

/* make a set of coincident control points and another that include the k1-th and the k2-th ones, respectively,
 * coincide. */
static void _zNURBS3DFitMerge(zNURBSFitter *fitter, int k1, int k2)
{
  int i, from, to;

  from = zMax( fitter->cp_same[k1], fitter->cp_same[k2] );
  to = zMin( fitter->cp_same[k1], fitter->cp_same[k2] );
  if( from == to ) return;
  for( i=from; i<fitter->cp_num; i++ )
    if( fitter->cp_same[i] == from ) fitter->cp_same[i] = to;
}

/* make all control points on edges of a NURBS coincide. An axis with only one control point is ignored. */
static bool _zNURBS3DFitPole(const zNURBS3D *nurbs, int flag, zNURBSFitter *fitter)
{
  static const int edge[2][2] = {
    { ZEO_NURBS3D_FIT_POLE_US, ZEO_NURBS3D_FIT_POLE_UE },
    { ZEO_NURBS3D_FIT_POLE_VS, ZEO_NURBS3D_FIT_POLE_VE },
  };
  int axis, side, i, k, step[2];

  step[0] = zNURBS3DCPNum(nurbs,1);
  step[1] = 1;
  for( axis=0; axis<2; axis++ )
    for( side=0; side<2; side++ ){
      if( !( flag & edge[axis][side] ) || zNURBS3DCPNum(nurbs,axis) == 1 ) continue;
      if( !_zNURBS3DFitEdgeIsClamped( fitter, axis, side ) ) return false;
      k = side * ( zNURBS3DCPNum(nurbs,axis) - 1 ) * step[axis];
      for( i=1; i<zNURBS3DCPNum(nurbs,1-axis); i++ )
        _zNURBS3DFitMerge( fitter, k, k + i * step[1-axis] );
    }
  return true;
}

/* move constraints of control points to the independent ones which they coincide with, unless the latter are
 * already fixed. Those on the fixed edges, the weights of which are also fixed, are prior to the corners. */
static void _zNURBS3DFitMoveFix(zNURBSFitter *fitter)
{
  int i, k;

  for( i=0; i<fitter->cp_num; i++ ){
    if( ( k = fitter->cp_same[i] ) == i ) continue;
    if( fitter->cp_is_fixed[i] &&
        ( !fitter->cp_is_fixed[k] || ( fitter->weight_is_fixed[i] && !fitter->weight_is_fixed[k] ) ) ){
      zRawVecCopy( zNURBSFitterCP(fitter,i), zNURBSFitterCP(fitter,k), 3 );
      fitter->cp_is_fixed[k] = true;
    }
    if( fitter->weight_is_fixed[i] && !fitter->weight_is_fixed[k] ){
      fitter->weight[k] = fitter->weight[i];
      fitter->weight_is_fixed[k] = true;
    }
  }
}

/* set points, parameters, weights and constraints for a fitter. A curve has parameters only along the
 * second axis. */
static bool _zNURBS3DFitSet(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param, int flag, zNURBSFitter *fitter)
{
  int i, j, k;

  for( k=0; k<zArraySize(point); k++ ){
    zRawVecCopy( zArrayElemNC(point,k)->e, zNURBSFitterPoint(fitter,k), 3 );
    zRawVecCopy( zArrayElemNC(param,k)->e+2-fitter->param_num, zNURBSFitterParam(fitter,k), fitter->param_num );
  }
  for( k=0, i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++, k++ )
      fitter->weight[k] = zNURBS3DWeight(nurbs,i,j);
  if( !_zNURBS3DFitClose( nurbs, flag, fitter ) ) return false; /* knots are possibly replaced */
  if( !_zNURBS3DFitPole( nurbs, flag, fitter ) ) return false;
  if( ( flag & ZM_NURBS_FIT_FIX_END ) && !_zNURBS3DFitFixCorner( nurbs, point, param, fitter ) ) return false;
  if( !_zNURBS3DFitFixEdge( nurbs, flag, fitter ) ) return false;
  _zNURBS3DFitMoveFix( fitter );
  return true;
}

/* get the solution from a fitter. */
static void _zNURBS3DFitGet(const zNURBSFitter *fitter, int flag, zNURBS3D *nurbs, zVec2DArray *param)
{
  int i, j, k;

  for( k=0, i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++, k++ ){
      zRawVecCopy( zNURBSFitterCP(fitter,k), zNURBS3DCP(nurbs,i,j)->e, 3 );
      zNURBS3DSetWeight( nurbs, i, j, fitter->weight[k] );
    }
  for( i=0; i<fitter->param_num; i++ )
    zVecCopyNC( fitter->param[i].knot, nurbs->param[2-fitter->param_num+i].knot );
  if( param && ( flag & ZM_NURBS_FIT_PARAM ) )
    for( k=0; k<zArraySize(param); k++ )
      zRawVecCopy( zNURBSFitterParam(fitter,k), zArrayElemNC(param,k)->e+2-fitter->param_num, fitter->param_num );
}

/* initialize a fitter of a NURBS curve / surface with the default settings. */
zNURBS3DFitter *zNURBS3DFitterInit(zNURBS3DFitter *fitter)
{
  zNURBS3DFitterSetFlag( fitter, 0 );
  zNURBS3DFitterSetRegCoeff( fitter, -1 );
  zNURBS3DFitterSetTol( fitter, 0 );
  zNURBS3DFitterSetIter( fitter, 0 );
  return fitter;
}

/* fit a NURBS curve / surface to points by a fitter. */
int zNURBS3DFitterSolve(const zNURBS3DFitter *fitter, zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param)
{
  zNURBSFitter _fitter;
  zVec2DArray param_chord;
  bool is_curve;
  int ret = -1;

  if( _zNURBS3DFitIsEmpty( nurbs ) ) return -1;
  if( zArraySize(point) == 0 || ( param && zArraySize(param) != zArraySize(point) ) ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_SIZEMISMATCH );
    return -1;
  }
  is_curve = zNURBS3DCPNum(nurbs,0) == 1;
  if( !param && !is_curve ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_NOPARAM );
    return -1;
  }
  zArrayInit( &param_chord );
  zNURBSFitterInit( &_fitter );
  if( !param ){
    zVec2DArrayAlloc( &param_chord, zArraySize(point) );
    if( zArraySize(&param_chord) == 0 ) return -1;
    zNURBS3DChordLengthParam( nurbs, point, 1, zArraySize(point), &param_chord );
  }
  if( zNURBSFitterAlloc( &_fitter, &nurbs->param[is_curve ? 1 : 0], is_curve ? NULL : &nurbs->param[1], 3, zArraySize(point) ) &&
      _zNURBS3DFitSet( nurbs, point, param ? param : &param_chord, fitter->flag, &_fitter ) ){
    _fitter.reg_coeff = fitter->reg_coeff < 0 ? 0 : fitter->reg_coeff;
    if( ( ret = zNURBSFitterSolve( &_fitter, fitter->flag, fitter->tol, fitter->iter ) ) >= 0 )
      _zNURBS3DFitGet( &_fitter, fitter->flag, nurbs, param );
  }
  zNURBSFitterFree( &_fitter );
  zVec2DArrayFree( &param_chord );
  return ret;
}

/* check if a NURBS and points are valid to fit a surface to scattered points. */
static bool _zNURBS3DFitScatterIsValid(const zNURBS3D *nurbs, const zVec3DArray *point)
{
  if( _zNURBS3DFitIsEmpty( nurbs ) ) return false;
  if( zNURBS3DCPNum(nurbs,0) == 1 || zNURBS3DCPNum(nurbs,1) == 1 ){
    ZRUNERROR( ZEO_ERR_NURBS_FIT_NOTSURFACE );
    return false;
  }
  if( zArraySize(point) == 0 ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return false;
  }
  return true;
}

/* settings to fit a surface to scattered points with constraints.
 * The parameters have to be optimized, since the initial ones are only approximate. */
static void _zNURBS3DFitterSetScatter(const zNURBS3DFitter *fitter, int constraint, zNURBS3DFitter *_fitter)
{
  *_fitter = *fitter;
  _fitter->flag = ( fitter->flag & ( ZM_NURBS_FIT_WEIGHT | ZM_NURBS_FIT_KNOT ) ) | ZM_NURBS_FIT_PARAM | constraint;
  if( _fitter->reg_coeff < 0 ) _fitter->reg_coeff = ZEO_NURBS3D_FIT_REG_COEFF_DEFAULT;
}

/* assign parameters on a NURBS surface to points on a closed surface by projecting them to their bounding
 * ellipsoid. u and v are proportional to the longitude and the latitude, respectively, about the longest axis.
 * The points are projected radially from the center, since the closest point on an ellipsoid is not
 * continuous with respect to a point inside of it. */
static bool _zNURBS3DBoundingEllipsParam(const zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param)
{
  zVec3DData data;
  zEllips3D be, *ret;
  zVec3D p;
  double angle[2], ts, te;
  int i, j;

  zVec3DDataAssignArray( &data, point );
  ret = zVec3DDataBoundingEllips( &data, &be );
  zVec3DDataDestroy( &data );
  if( !ret ) return false;
  if( zEllips3DRadiusZ(&be) == 0 ){ /* the shortest axis */
    ZRUNERROR( ZEO_ERR_NURBS_FIT_FLAT );
    return false;
  }
  for( i=0; i<zArraySize(point); i++ ){
    zXform3DInv( &be.f, zArrayElemNC(point,i), &p );
    for( j=0; j<3; j++ ) p.e[j] /= be.radius.e[j];
    angle[0] = atan2( p.c.z, p.c.y ) / zPIx2 + 0.5;
    angle[1] = atan2( p.c.x, sqrt( zSqr(p.c.y) + zSqr(p.c.z) ) ) / zPI + 0.5;
    for( j=0; j<2; j++ ){
      ts = zNURBS3DKnotS(nurbs,j);
      te = zNURBS3DKnotE(nurbs,j);
      zArrayElemNC(param,i)->e[j] = zLimit( ts + ( te - ts ) * angle[j], ts, te );
    }
  }
  return true;
}

/* fit a closed NURBS surface to scattered points by a fitter.
 * The surface can be smoothly closed only if the knots are not optimized. */
int zNURBS3DFitterSolveClosed(const zNURBS3DFitter *fitter, zNURBS3D *nurbs, const zVec3DArray *point)
{
  zNURBS3DFitter _fitter;
  zVec2DArray param;
  int ret = -1;

  if( !_zNURBS3DFitScatterIsValid( nurbs, point ) ) return -1;
  _zNURBS3DFitterSetScatter( fitter, ZEO_NURBS3D_FIT_POLE_V |
    ( fitter->flag & ZM_NURBS_FIT_KNOT ? ZEO_NURBS3D_FIT_JOIN_U : ZEO_NURBS3D_FIT_CLOSE_U ), &_fitter );
  zVec2DArrayAlloc( &param, zArraySize(point) );
  if( zArraySize(&param) == 0 ) return -1;
  if( _zNURBS3DBoundingEllipsParam( nurbs, point, &param ) )
    ret = zNURBS3DFitterSolve( &_fitter, nurbs, point, &param );
  zVec2DArrayFree( &param );
  return ret;
}

/* develop points on an open surface by projecting them to the plane that spans the principal components. */
static bool _zNURBS3DFitDevelopPlane(const zVec3DArray *point, zVec2DArray *dev)
{
  zVec3DData data;
  zVec3D center, axis[3], p;
  double pc[3];
  int i, n;
  bool ret;

  zVec3DDataAssignArray( &data, point );
  ret = zVec3DDataBaryPCA( &data, &center, pc, axis );
  zVec3DDataDestroy( &data );
  if( !ret ) return false;
  n = pc[0] < pc[1] ? ( pc[0] < pc[2] ? 0 : 2 ) : ( pc[1] < pc[2] ? 1 : 2 ); /* normal to the plane */
  for( i=0; i<zArraySize(point); i++ ){
    zVec3DSub( zArrayElemNC(point,i), &center, &p );
    zVec2DCreate( zArrayElemNC(dev,i), zVec3DInnerProd(&axis[(n+1)%3],&p), zVec3DInnerProd(&axis[(n+2)%3],&p) );
  }
  return true;
}

/* develop points on an open surface based on the angles from their mean direction and the azimuths about it
 * seen from the center of the bounding ellipsoid. It fails without messages, since it is an alternative to
 * the projection to a plane. */
static bool _zNURBS3DFitDevelopPolar(const zVec3DArray *point, zVec2DArray *dev)
{
  zVec3DData data;
  zEllips3D be, *ret;
  zVec3D mean, axis[2], p;
  double r, x, y;
  int i, j;

  zVec3DDataAssignArray( &data, point );
  ret = zVec3DDataBoundingEllips( &data, &be );
  zVec3DDataDestroy( &data );
  if( !ret || zEllips3DRadiusZ(&be) == 0 ) return false;
  zVec3DZero( &mean );
  for( i=0; i<zArraySize(point); i++ ){
    zXform3DInv( &be.f, zArrayElemNC(point,i), &p );
    for( j=0; j<3; j++ ) p.e[j] /= be.radius.e[j];
    if( ( r = zVec3DNorm( &p ) ) > 0 ) zVec3DCatDRC( &mean, 1.0/r, &p );
  }
  if( zVec3DNorm( &mean ) < zTOL * zArraySize(point) ) return false;
  zVec3DNormalizeDRC( &mean, 0 );
  zVec3DOrthonormalSpace( &mean, &axis[0], &axis[1] );
  for( i=0; i<zArraySize(point); i++ ){
    zXform3DInv( &be.f, zArrayElemNC(point,i), &p );
    for( j=0; j<3; j++ ) p.e[j] /= be.radius.e[j];
    x = zVec3DInnerProd( &axis[0], &p );
    y = zVec3DInnerProd( &axis[1], &p );
    r = sqrt( x*x + y*y );
    r = r == 0 ? 0 : atan2( r, zVec3DInnerProd( &mean, &p ) ) / r;
    zVec2DCreate( zArrayElemNC(dev,i), r*x, r*y );
  }
  return true;
}

/* directions of the sides of the minimum-area bounding rectangle of a convex polygon and the size of it.
 * One of the sides is on an edge of the polygon. */
static void _zNURBS3DFitMinRect(const zPG2D *ch, zVec2D axis[2], double size[2])
{
  zVec2D e[2];
  double d, dmin, dmax, s[2], area, area_min = HUGE_VAL;
  int i, j, k;

  zVec2DCreate( &axis[0], 1, 0 );
  zVec2DCreate( &axis[1], 0, 1 );
  size[0] = size[1] = 1;
  for( i=0; i<zPG2DVertNum(ch); i++ ){
    zVec2DSub( zPG2DVert(ch,(i+1)%zPG2DVertNum(ch)), zPG2DVert(ch,i), &e[0] );
    if( ( d = zVec2DNorm( &e[0] ) ) == 0 ) continue; /* underflow */
    zVec2DDivDRC( &e[0], d );
    zVec2DCreate( &e[1], -e[0].c.y, e[0].c.x );
    for( j=0; j<2; j++ ){
      dmin = HUGE_VAL;
      dmax = -HUGE_VAL;
      for( k=0; k<zPG2DVertNum(ch); k++ ){
        d = zVec2DInnerProd( &e[j], zPG2DVert(ch,k) );
        if( d < dmin ) dmin = d;
        if( d > dmax ) dmax = d;
      }
      s[j] = dmax - dmin;
    }
    if( ( area = s[0] * s[1] ) < area_min ){
      area_min = area;
      for( j=0; j<2; j++ ){
        axis[j] = e[j];
        size[j] = s[j];
      }
    }
  }
}

/* convert developed points to parameters on a NURBS surface. The minimum-area bounding rectangle is mapped to
 * the domain of the parameters, and the points are spread from the center of their convex hull for the
 * outline of it to coincide with the edges of the domain. Otherwise, the surface would stick out at the
 * corners of the domain, around which no points exist. */
static bool _zNURBS3DFitSpread(const zNURBS3D *nurbs, zVec2DArray *param)
{
  zVec2DData data;
  zPG2D ch, *ret;
  zVec2D center, axis[2], e, p, v;
  double size[2], *edge, r, d, s, t;
  int i, j, n;

  zVec2DDataAssignArray( &data, param );
  ret = zVec2DDataConvexHull( &data, &ch );
  zVec2DDataDestroy( &data );
  if( !ret ) return false;
  n = zPG2DVertNum(&ch);
  zPG2DBarycenter( &ch, &center );
  _zNURBS3DFitMinRect( &ch, axis, size );
  if( !( edge = zAlloc( double, 2*n ) ) ){
    ZALLOCERROR();
    zPG2DDestroy( &ch );
    return false;
  }
  for( i=0; i<n; i++ ){ /* outward normal vectors divided by the distances from the center to the edges */
    zVec2DSub( zPG2DVert(&ch,(i+1)%n), zPG2DVert(&ch,i), &e );
    zVec2DSub( zPG2DVert(&ch,i), &center, &v );
    if( ( d = e.c.y * v.c.x - e.c.x * v.c.y ) > 0 ){
      edge[2*i]   = e.c.y / d;
      edge[2*i+1] =-e.c.x / d;
    }
  }
  for( i=0; i<zArraySize(param); i++ ){
    zVec2DSub( zArrayElemNC(param,i), &center, &v );
    for( r=0, j=0; j<n; j++ ) /* r = 1 on the outline */
      r = zMax( r, edge[2*j] * v.c.x + edge[2*j+1] * v.c.y );
    if( r > 1 - zTOL ) r = 1;
    for( j=0; j<2; j++ ) p.e[j] = zVec2DInnerProd( &axis[j], &v ) / size[j];
    s = zMax( fabs(p.c.x), fabs(p.c.y) );
    for( j=0; j<2; j++ ){
      t = s == 0 ? 0.5 : 0.5 * ( 1 + r * ( p.e[j] / s ) );
      zArrayElemNC(param,i)->e[j] = ( 1 - t ) * zNURBS3DKnotS(nurbs,j) + t * zNURBS3DKnotE(nurbs,j);
    }
  }
  zFree( edge );
  zPG2DDestroy( &ch );
  return true;
}

/* sum of the squared distances between points and those on a NURBS surface at the corresponding parameters. */
static double _zNURBS3DFitResidual(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param)
{
  zVec3D p;
  double res = 0;
  int i;

  for( i=0; i<zArraySize(point); i++ ){
    zNURBS3DVec( nurbs, zArrayElemNC(param,i)->c.x, zArrayElemNC(param,i)->c.y, &p );
    res += zVec3DSqrDist( &p, zArrayElemNC(point,i) );
  }
  return res;
}

/* fit an open NURBS surface to scattered points by a fitter.
 * The points are developed to a plane in two ways, the better of which is chosen by comparing the residuals
 * of linear fitting. */
int zNURBS3DFitterSolveOpen(const zNURBS3DFitter *fitter, zNURBS3D *nurbs, const zVec3DArray *point)
{
  bool (* const develop[])(const zVec3DArray*, zVec2DArray*) = { _zNURBS3DFitDevelopPlane, _zNURBS3DFitDevelopPolar };
  zNURBS3DFitter _fitter, linear;
  zNURBS3D tmp;
  zVec2DArray param[2];
  double res, res_min = HUGE_VAL;
  int i, best = -1, ret = -1;

  if( !_zNURBS3DFitScatterIsValid( nurbs, point ) ) return -1;
  _zNURBS3DFitterSetScatter( fitter, 0, &_fitter );
  linear = _fitter;
  linear.flag = 0;
  if( !zNURBS3DClone( nurbs, &tmp ) ) return -1;
  for( i=0; i<2; i++ ){
    zVec2DArrayAlloc( &param[i], zArraySize(point) );
    if( zArraySize(&param[i]) == 0 || !develop[i]( point, &param[i] ) || !_zNURBS3DFitSpread( nurbs, &param[i] ) ||
        zNURBS3DFitterSolve( &linear, &tmp, point, &param[i] ) < 0 ) continue;
    if( ( res = _zNURBS3DFitResidual( &tmp, point, &param[i] ) ) < res_min ){
      res_min = res;
      best = i;
    }
  }
  if( best >= 0 ) ret = zNURBS3DFitterSolve( &_fitter, nurbs, point, &param[best] );
  for( i=0; i<2; i++ ) zVec2DArrayFree( &param[i] );
  zNURBS3DDestroy( &tmp );
  return ret;
}

/* initialize a fitter with the specified settings. */
static zNURBS3DFitter *_zNURBS3DFitterCreate(zNURBS3DFitter *fitter, int flag, double tol, int iter)
{
  zNURBS3DFitterInit( fitter );
  zNURBS3DFitterSetFlag( fitter, flag );
  zNURBS3DFitterSetTol( fitter, tol );
  zNURBS3DFitterSetIter( fitter, iter );
  return fitter;
}

/* fit a NURBS curve / surface to points. */
int zNURBS3DFit(zNURBS3D *nurbs, const zVec3DArray *point, zVec2DArray *param, int flag, double tol, int iter)
{
  zNURBS3DFitter fitter;

  return zNURBS3DFitterSolve( _zNURBS3DFitterCreate( &fitter, flag, tol, iter ), nurbs, point, param );
}

/* fit a closed NURBS surface to scattered points. */
int zNURBS3DFitClosed(zNURBS3D *nurbs, const zVec3DArray *point, int flag, double tol, int iter)
{
  zNURBS3DFitter fitter;

  return zNURBS3DFitterSolveClosed( _zNURBS3DFitterCreate( &fitter, flag, tol, iter ), nurbs, point );
}

/* fit an open NURBS surface to scattered points. */
int zNURBS3DFitOpen(zNURBS3D *nurbs, const zVec3DArray *point, int flag, double tol, int iter)
{
  zNURBS3DFitter fitter;

  return zNURBS3DFitterSolveOpen( _zNURBS3DFitterCreate( &fitter, flag, tol, iter ), nurbs, point );
}
