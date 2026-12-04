/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_ph3d_dae - polyhedron I/O on DAE format.
 */

#include <zeo/zeo_ph3d.h>

/* source geometry in DAE */
typedef enum{ ZEO_DAE_COORD_INVALID=-1, ZEO_DAE_XYZ, ZEO_DAE_TEXTURE } zDAECoordType;
typedef struct{
  char *id;
  uint count;
  uint vcount;
  uint stride;
  char *content;
  int accessor[3];
  zDAECoordType type;
} zDAESrc;

static zDAESrc *_zDAESrcInit(zDAESrc *s)
{
  s->id = NULL;
  s->count = s->vcount = s->stride = 0;
  s->content = NULL;
  s->accessor[0] = s->accessor[1] = s->accessor[2] = 0;
  s->type = ZEO_DAE_COORD_INVALID;
  return s;
}

static void _zDAESrcDestroy(zDAESrc *s)
{
  zXMLFree( s->id );
  zXMLFree( s->content );
}

ZEDA_DEF_LIST_CLASS( zDAESrcList, zDAESrcCell, zDAESrc );

static void _zDAESrcListDestroy(zDAESrcList *slist)
{
  zDAESrcCell *sc;

  while( !zListIsEmpty( slist ) ){
    zListDeleteHead( slist, &sc );
    _zDAESrcDestroy( &sc->data );
    free( sc );
  }
}

static zDAESrc *_zDAESrcFind(zDAESrcList *slist, const char *str)
{
  zDAESrcCell *sc;

  if( str )
    zListForEach( slist, sc )
      if( sc->data.id && strcmp( sc->data.id, str ) == 0 ) return &sc->data;
  return NULL;
}

/* primitive of mesh in DAE */
typedef struct{
  char *vcount;
  uint pcount;
  uint ni;
  uint voffset;
  char *p;
} zDAEPrimitive;

zDAEPrimitive *_zDAEPrimitiveInit(zDAEPrimitive *p)
{
  p->vcount = p->p = NULL;
  p->pcount = 0;
  p->ni = 0;
  p->voffset = 0;
  return p;
}

static void _zDAEPrimitiveDestroy(zDAEPrimitive *p)
{
  zXMLFree( p->vcount );
  zXMLFree( p->p );
}

ZEDA_DEF_LIST_CLASS( zDAEPrimitiveList, zDAEPrimitiveCell, zDAEPrimitive );

static void _zDAEPrimitiveListDestroy(zDAEPrimitiveList *plist)
{
  zDAEPrimitiveCell *pc;

  while( !zListIsEmpty( plist ) ){
    zListDeleteHead( plist, &pc );
    _zDAEPrimitiveDestroy( &pc->data );
    free( pc );
  }
}

/* mesh geometry in DAE */
typedef struct{
  zDAESrcList slist;
  zDAESrc *vert;
  char *id;
  char *vid;
  zDAEPrimitiveList plist;
  zFrame3D f;
} zDAEMesh;

static zDAEMesh *_zDAEMeshInit(zDAEMesh *mesh)
{
  zListInit( &mesh->slist );
  mesh->vert = NULL;
  mesh->id = mesh->vid = NULL;
  zListInit( &mesh->plist );
  zFrame3DIdent( &mesh->f );
  return mesh;
}

static void _zDAEMeshDestroy(zDAEMesh *mesh)
{
  _zDAESrcListDestroy( &mesh->slist );
  _zDAEPrimitiveListDestroy( &mesh->plist );
  zXMLFree( mesh->id );
  zXMLFree( mesh->vid );
}

ZEDA_DEF_LIST_CLASS( zDAEMeshList, zDAEMeshCell, zDAEMesh );

static void _zDAEMeshListDestroy(zDAEMeshList *mlist)
{
  zDAEMeshCell *mc;

  while( !zListIsEmpty( mlist ) ){
    zListDeleteHead( mlist, &mc );
    _zDAEMeshDestroy( &mc->data );
    free( mc );
  }
}

static zDAEMesh *_zDAEMeshListFind(zDAEMeshList *mlist, const char *id)
{
  zDAEMeshCell *mc;

  if( id )
    zListForEach( mlist, mc )
      if( mc->data.id && strcmp( mc->data.id, id ) == 0 ) return &mc->data;
  return NULL;
}

/* evaluate source geometries */

static bool _zDAESrcEvalFloatArray(xmlNode *node, zDAESrc *s)
{
  xmlAttr *attr;

  zXMLForEachAttr( node, attr ){
    zXMLCheckAttrAndExec( attr, "count", s->count = zXMLGetAttrInt( attr ) );
  }
  zXMLFree( s->content ); /* in case of duplicate arrays */
  s->content = zXMLGetContent( node );
  return true;
}

static bool _zDAESrcSetAccessor(xmlNode *node, zDAESrc *s, int i)
{
  xmlAttr *attr;
  char *val;

  zXMLForEachAttr( node, attr ){
    if( zXMLCheckStr( attr->name, "name" ) ){
      if( !( val = zXMLGetAttrVal( attr ) ) ) continue;
      switch( val[0] ){
      case 'x': case 'X': s->accessor[i] = zX; s->type = ZEO_DAE_XYZ;     break;
      case 'y': case 'Y': s->accessor[i] = zY; s->type = ZEO_DAE_XYZ;     break;
      case 'z': case 'Z': s->accessor[i] = zZ; s->type = ZEO_DAE_XYZ;     break;
      case 's': case 'S': s->accessor[i] = zX; s->type = ZEO_DAE_TEXTURE; break;
      case 't': case 'T': s->accessor[i] = zY; s->type = ZEO_DAE_TEXTURE; break;
      }
      zXMLFree( val );
    }
  }
  return true;
}

static bool _zDAESrcEvalAccessor(xmlNode *node, zDAESrc *s)
{
  xmlNode *np;
  xmlAttr *attr;
  uint i;

  if( !( node = zXMLFindNodeElement( node, "accessor" ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_ACCESSOR_UNASSIGNED, s->id );
    return false;
  }
  zXMLForEachAttr( node, attr ){
    zXMLCheckAttrAndExec( attr, "count",  s->vcount = zXMLGetAttrInt( attr ) ) else;
    zXMLCheckAttrAndExec( attr, "stride", s->stride = zXMLGetAttrInt( attr ) );
  }
  if( s->vcount * s->stride != s->count ){
    ZRUNERROR( ZEO_ERR_DAE_SIZEMISMATCH_ARRAY, s->vcount * s->stride, s->count );
    return false;
  }
  i = 0;
  zXMLForEachNode( node->children, np ){
    zXMLCheckElementAndExec( np, "param", _zDAESrcSetAccessor( np, s, i++ ) );
    if( i > s->stride ){
      ZRUNERROR( ZEO_ERR_DAE_STRIDEMISMATCH, i, s->stride );
      return false;
    }
  }
  return true;
}

static bool _zDAESrcEval(xmlNode *node, zDAESrcList *slist)
{
  xmlNode *np;
  zDAESrcCell *sc;

  if( !( sc = zAlloc( zDAESrcCell, 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  _zDAESrcInit( &sc->data );
  zListInsertHead( slist, sc );
  sc->data.id = zXMLFindNodeAttr( node, "id" );
  zXMLForEachNode( node->children, np ){
    zXMLCheckElementAndExec( np, "float_array",      _zDAESrcEvalFloatArray( np, &sc->data ) ) else;
    zXMLCheckElementAndExec( np, "technique_common", _zDAESrcEvalAccessor( np->children, &sc->data ) );
  }
  return true;
}

/* copy a local URI without the leading # to a buffer. */
static char *_zDAEEvalURI(xmlNode *node, const char *name, char *buf, size_t size)
{
  char *id;

  if( !( id = zXMLFindNodeAttr( node, name ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_EMPTY_URI );
    return NULL;
  }
  if( id[0] != '#' ){ /* only local URI is accepted. */
    ZRUNERROR( ZEO_ERR_DAE_INVALID_URI, id );
    buf = NULL;
  } else
    zStrCopy( buf, &id[1], size );
  zXMLFree( id );
  return buf;
}

static bool _zDAESrcEvalVert(xmlNode *node, zDAEMesh *mesh)
{
  xmlNode *np;
  xmlAttr *attr;
  char source_id[BUFSIZ];

  zXMLFree( mesh->vid ); /* in case of duplicate vertices */
  mesh->vid = zXMLFindNodeAttr( node, "id" );
  zXMLForEachNode( node->children, np ){
    if( !zXMLCheckElement( np, "input" ) ) continue;
    zXMLForEachAttr( np, attr ){
      if( !zXMLCheckAttrVal( attr, "semantic", "POSITION" ) ) continue;
      if( !_zDAEEvalURI( np, "source", source_id, BUFSIZ ) ) break;
      if( !( mesh->vert = _zDAESrcFind( &mesh->slist, source_id ) ) ){
        ZRUNERROR( ZEO_ERR_DAE_UNKNOWN_SRC, source_id );
        return false;
      }
      if( mesh->vert->type != ZEO_DAE_XYZ ){
        ZRUNERROR( ZEO_ERR_DAE_INVALID_SRC );
        return false;
      }
      return true;
    }
  }
  ZRUNERROR( ZEO_ERR_DAE_VERT_UNASSIGNED );
  return false;
}

static bool _zDAEPrimitiveEvalFace(xmlNode *node, zDAEMesh *mesh)
{
  xmlNode *np;
  xmlAttr *attr;
  char source_id[BUFSIZ];
  uint offset;
  zDAEPrimitiveCell *pc;

  if( !( pc = zAlloc( zDAEPrimitiveCell, 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  _zDAEPrimitiveInit( &pc->data );
  zListInsertHead( &mesh->plist, pc );

  pc->data.pcount = zXMLFindNodeAttrInt( node, "count" );
  zXMLForEachNode( node->children, np ){
    if( zXMLCheckElement( np, "input" ) ){
      if( ( offset = zXMLFindNodeAttrInt( np, "offset" ) ) > pc->data.ni )
        pc->data.ni = offset;
      zXMLForEachAttr( np, attr ){
        if( !zXMLCheckAttrVal( attr, "semantic", "VERTEX" ) ) continue;
        if( !_zDAEEvalURI( np, "source", source_id, BUFSIZ ) ) return false;
        pc->data.voffset = offset;
        if( !mesh->vid || strcmp( mesh->vid, source_id ) != 0 ){
          ZRUNERROR( ZEO_ERR_DAE_IDENTMISMATCH, mesh->vid, source_id );
          return false;
        }
      }
    } else
    if( zXMLCheckElement( np, "vcount" ) ){
      zXMLFree( pc->data.vcount ); /* in case of duplicate elements */
      pc->data.vcount = zXMLGetContent( np );
    } else
    if( zXMLCheckElement( np, "p" ) ){
      zXMLFree( pc->data.p ); /* in case of duplicate elements */
      pc->data.p = zXMLGetContent( np );
    }
  }
  pc->data.ni++;
  return true;
}

static bool _zDAEMeshEval(xmlNode *node, xmlNode *geometry, zDAEMeshList *mlist)
{
  xmlNode *np;
  zDAEMeshCell *mc;

  if( !( mc = zAlloc( zDAEMeshCell, 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  _zDAEMeshInit( &mc->data );
  zListInsertHead( mlist, mc );
  mc->data.id = zXMLFindNodeAttr( geometry, "id" );
  zXMLForEachNode( node, np ){ /* create source list */
    zXMLCheckElementAndExec( np, "source", _zDAESrcEval( np, &mc->data.slist ) );
  }
  zXMLForEachNode( node, np ){ /* evaluate vertices */
    zXMLCheckElementAndExec( np, "vertices", _zDAESrcEvalVert( np, &mc->data ) );
  }
  zXMLForEachNode( node, np ){ /* evaluate faces */
    zXMLCheckElementAndExec( np, "polylist",  _zDAEPrimitiveEvalFace( np, &mc->data ) ) else
    zXMLCheckElementAndExec( np, "triangles", _zDAEPrimitiveEvalFace( np, &mc->data ) );
    /* other primitives than polylist (lines, linestrips, polygons, trifans,
       tristrips) are ignored. */
  }
  return true;
}

static bool _zDAEMeshEvalGeometry(xmlNode *node, zDAEMeshList *mlist)
{
  xmlNode *np;

  zXMLForEachNode( node->children, np ){
    zXMLCheckElementAndExec( np, "mesh", _zDAEMeshEval( np->children, node, mlist ) );
  }
  return true;
}

static bool _zDAEEvalLibraryGeometries(xmlNode *node, zDAEMeshList *mlist)
{
  xmlNode *np;

  zXMLForEachNode( node, np ){
    zXMLCheckElementAndExec( np, "geometry", _zDAEMeshEvalGeometry( np, mlist ) );
    /* attributes (id, name) are ignored. */
  }
  return true;
}

static bool _zDAEGetXform(xmlNode *node, zFrame3D *f)
{
  char *str;
  double p, q, r, s;

  if( !( str = zXMLGetContent( node ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_EMPTYNODE );
    return false;
  }
  sscanf( str, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
    &zFrame3DAtt(f)->c.xx, &zFrame3DAtt(f)->c.xy, &zFrame3DAtt(f)->c.xz, &zFrame3DPos(f)->c.x,
    &zFrame3DAtt(f)->c.yx, &zFrame3DAtt(f)->c.yy, &zFrame3DAtt(f)->c.yz, &zFrame3DPos(f)->c.y,
    &zFrame3DAtt(f)->c.zx, &zFrame3DAtt(f)->c.zy, &zFrame3DAtt(f)->c.zz, &zFrame3DPos(f)->c.z,
    &p, &q, &r, &s );
  zXMLFree( str );
  zVec3DDivDRC( zFrame3DPos(f), s );
  zMat3DDivDRC( zFrame3DAtt(f), s );
  return true;
}

static bool _zDAEGetTrans(xmlNode *node, zFrame3D *f)
{
  char *str;
  zVec3D p;

  if( !( str = zXMLGetContent( node ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_EMPTYNODE );
    return false;
  }
  sscanf( str, "%lf %lf %lf", &p.c.x, &p.c.y, &p.c.z );
  zXMLFree( str );
  zVec3DAddDRC( zFrame3DPos(f), &p );
  return true;
}

static bool _zDAEGetRot(xmlNode *node, zFrame3D *f)
{
  char *str;
  double q;
  zVec3D aa;

  if( !( str = zXMLGetContent( node ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_EMPTYNODE );
    return false;
  }
  sscanf( str, "%lf %lf %lf %lf", &aa.c.x, &aa.c.y, &aa.c.z, &q );
  zXMLFree( str );
  zVec3DMulDRC( &aa, zDeg2Rad(q) );
  zMat3DRotDRC( zFrame3DAtt(f), &aa );
  return true;
}

static bool _zDAEGetScale(xmlNode *node, zFrame3D *f)
{
  char *str;
  double rx, ry, rz;

  if( !( str = zXMLGetContent( node ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_EMPTYNODE );
    return false;
  }
  sscanf( str, "%lf %lf %lf", &rx, &ry, &rz );
  zXMLFree( str );
  zFrame3DAtt(f)->c.xx *= rx;
  zFrame3DAtt(f)->c.yx *= rx;
  zFrame3DAtt(f)->c.zx *= rx;
  zFrame3DAtt(f)->c.xy *= ry;
  zFrame3DAtt(f)->c.yy *= ry;
  zFrame3DAtt(f)->c.zy *= ry;
  zFrame3DAtt(f)->c.xz *= rz;
  zFrame3DAtt(f)->c.yz *= rz;
  zFrame3DAtt(f)->c.zz *= rz;
  return true;
}

static bool _zDAEEvalXform(xmlNode *node, zDAEMeshList *mlist)
{
  xmlNode *np;
  zFrame3D f;
  zDAEMesh *mesh = NULL;
  char id[BUFSIZ];

  zFrame3DIdent( &f );
  zXMLForEachNode( node, np ){
    zXMLCheckElementAndExec( np, "matrix",    _zDAEGetXform( np, &f ) ) else
    zXMLCheckElementAndExec( np, "translate", _zDAEGetTrans( np, &f ) ) else
    zXMLCheckElementAndExec( np, "rotate",    _zDAEGetRot( np, &f ) ) else
    zXMLCheckElementAndExec( np, "scale",     _zDAEGetScale( np, &f ) ) else
    if( zXMLCheckElement( np, "instance_geometry" ) ){
      if( !_zDAEEvalURI( np, "url", id, BUFSIZ ) ) return false;
      mesh = _zDAEMeshListFind( mlist, id );
    }
  }
  if( mesh )
    zFrame3DCopy( &f, &mesh->f );
  return true;
}

static bool _zDAEEvalLibraryVisualScenes(xmlNode *node, zDAEMeshList *mlist)
{
  xmlNode *np;

  if( !( node = zXMLFindNodeElement( node, "visual_scene" ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_SCENE_UNDEF );
    return false;
  }
  zXMLForEachNode( node->children, np ){
    zXMLCheckElementAndExec( np, "node", _zDAEEvalXform( np->children, mlist ) );
  }
  return true;
}

static bool _zDAEEval(xmlNode *node, zDAEMeshList *mlist)
{
  xmlNode *np;

  if( !( np = zXMLFindNodeElement( node, "COLLADA" ) ) ){
    ZRUNERROR( ZEO_ERR_DAE_NOTCOLLADA );
    return false;
  }
  zXMLForEachNode( node->children, np ){
    zXMLCheckElementAndExec( np, "library_geometries", _zDAEEvalLibraryGeometries( np->children, mlist ) ) else
    zXMLCheckElementAndExec( np, "library_visual_scenes", _zDAEEvalLibraryVisualScenes( np->children, mlist ) );
  }
  /* other element nodes than library_geometries (asset, library_images,
     library_effects, library_materials, library_controllers, library_visual_scenes,
     and scene) are ignored. */
  if( zListIsEmpty( mlist ) ){
    ZRUNERROR( ZEO_ERR_DAE_NOGEOMETRY );
    return false;
  }
  return true;
}

static zPH3D *_zDAEMeshList2PH3D(zPH3D *ph, zDAEMeshList *mlist)
{
  zDAEMeshCell *mc;
  zDAEPrimitiveCell *pc;
  uint nv, nf, ns, vi[3];
  uint i, j, k, vo, fo;
  char *sp, *vp, buf[BUFSIZ];

  zPH3DInit( ph );
  /* count vertices and faces */
  nv = nf = 0;
  zListForEach( mlist, mc ){
    if( !mc->data.vert ){
      ZRUNERROR( ZEO_ERR_DAE_VERT_UNASSIGNED );
      return NULL;
    }
    nv += mc->data.vert->vcount;
    zListForEach( &mc->data.plist, pc )
      nf += pc->data.pcount;
  }
  zPH3DAlloc( ph, nv, nf );
  /* read vertices */
  vo = 0;
  zListForEach( mlist, mc ){
    sp = mc->data.vert->content;
    for( i=0; i<mc->data.vert->vcount; i++ ){
      for( j=0; j<mc->data.vert->stride; j++ ){
        sp = zSTokenSkim( sp, buf, BUFSIZ );
        zPH3DVert(ph,vo+i)->e[mc->data.vert->accessor[j]] = atof( buf );
      }
      zXform3DDRC( &mc->data.f, zPH3DVert(ph,vo+i) );
    }
    vo += mc->data.vert->vcount;
    zeo_ph_echo_while_reading ? eprintf( "\r%d/%d vertex", i, mc->data.vert->vcount ) : 0;
  }
  zeo_ph_echo_while_reading ? eprintf( "\n" ) : 0;
  /* read faces */
  vo = fo = 0;
  zListForEach( mlist, mc ){
    zListForEach( &mc->data.plist, pc ){
      sp = pc->data.p;
      vp = pc->data.vcount;
      for( i=0; i<pc->data.pcount; i++ ){
        if( vp ){ /* polylist */
          vp = zSTokenSkim( vp, buf, BUFSIZ );
          if( ( ns = atoi( buf ) ) != 3 ){
            ZRUNERROR( ZEO_ERR_DAE_UNSUPPORTED_PRIM );
            break;
          }
        } else /* triangles */
          ns = 3;
        for( j=0; j<ns; j++ ){
          for( k=0; k<pc->data.ni; k++ ){
            sp = zSTokenSkim( sp, buf, BUFSIZ );
            if( k == pc->data.voffset ) vi[j] = atoi( buf );
          }
        }
        zTri3DCreate( zPH3DFace(ph,fo+i), zPH3DVert(ph,vo+vi[0]), zPH3DVert(ph,vo+vi[1]), zPH3DVert(ph,vo+vi[2]) );
        zeo_ph_echo_while_reading ? eprintf( "\r%d/%d face", i, pc->data.pcount ) : 0;
      }
      fo += pc->data.pcount;
      zeo_ph_echo_while_reading ? eprintf( "\n" ) : 0;
    }
    vo += mc->data.vert->vcount;
  }
  return ph;
}

/* read a 3D polyhedron in DAE format. */
zPH3D *zPH3DReadFileDAE(zPH3D *ph, const char *filename)
{
  xmlDoc *doc;
  zDAEMeshList mlist;

  zXMLInit();
  if( !( doc = xmlReadFile( filename, NULL, XML_PARSE_RECOVER | XML_PARSE_COMPACT ) ) ){
    ZOPENERROR( filename );
    return NULL;
  }
  zListInit( &mlist );
  if( !_zDAEEval( xmlDocGetRootElement( doc ), &mlist ) ){
    ZRUNERROR( ZEO_ERR_DAE_INVALID_PRIM, filename );
    ph = NULL;
  } else
  if( !_zDAEMeshList2PH3D( ph, &mlist ) ){
    ZRUNERROR( ZEO_ERR_DAE_FAILURE, filename );
    ph = NULL;
  }
  _zDAEMeshListDestroy( &mlist );
  xmlFreeDoc( doc );
  xmlCleanupParser();
  return ph;
}
