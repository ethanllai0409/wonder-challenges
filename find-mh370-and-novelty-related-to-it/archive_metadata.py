"""Inspect public COG metadata inside the GA nested archive using HTTP ranges.

No full raster download, no raster execution, and no extraction of remote
filenames. All reads are bounded and pinned to the original ETag and size.
"""
import io
import json
import math
import time
import urllib.request
import zipfile
from pathlib import Path
import tifffile

ROOT=Path(__file__).resolve().parent
URL='https://files.ausseabed.gov.au/survey/MH370-Phase2-SOnarImagery-Backscatter-5m-2018.zip'
SIZE=5741836074
ETAG='"1cca5764c5f86917f88596b2097eddf5-1096"'


class RangeFile(io.RawIOBase):
    def __init__(self):
        self.position=0;self.cache={};self.bytes_fetched=0;self.requests=0
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.position
    def seek(self,offset,whence=0):
        value=offset if whence==0 else self.position+offset if whence==1 else SIZE+offset
        if not 0<=value<=SIZE:raise ValueError('Seek outside archive')
        self.position=value;return value
    def block(self,index):
        if index not in self.cache:
            cache_dir=ROOT/'data'/'range-cache';cache_dir.mkdir(parents=True,exist_ok=True)
            path=cache_dir/f'{index}.bin'
            a=index*1048576;b=min(SIZE,a+1048576)-1
            if path.exists():
                raw=path.read_bytes()
                if len(raw)!=b-a+1:raise ValueError('Cached block length mismatch')
                self.cache[index]=raw;return raw
            req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}','If-Match':ETAG})
            with urllib.request.urlopen(req,timeout=60) as r:
                if r.status!=206 or r.headers['Content-Range']!=f'bytes {a}-{b}/{SIZE}':
                    raise ValueError('Range or pinned object changed')
                raw=r.read(b-a+2)
            if len(raw)!=b-a+1:raise ValueError('Length mismatch')
            self.bytes_fetched+=len(raw);self.requests+=1
            if self.bytes_fetched>32*1024*1024:raise ValueError('Metadata transfer budget exceeded')
            self.cache[index]=raw
            path.write_bytes(raw)
            time.sleep(.15)
        return self.cache[index]
    def read(self,size=-1):
        if size<0:raise ValueError('Unbounded read refused')
        size=min(size,SIZE-self.position)
        if size>12*1024*1024:raise ValueError('Oversized read refused')
        parts=[]
        while size:
            index,offset=divmod(self.position,1048576)
            part=self.block(index)[offset:offset+size]
            self.position+=len(part);size-=len(part);parts.append(part)
        return b''.join(parts)


def run():
    remote=RangeFile();rows=[]
    with zipfile.ZipFile(remote) as outer:
        for sensor,fragment in [('deeptow','Deep Tow'),('gophoenix','GoPhoenix')]:
            member,=[q for q in outer.infolist() if q.filename.startswith(fragment)]
            assert member.compress_type==zipfile.ZIP_STORED
            with outer.open(member) as raw_inner,zipfile.ZipFile(raw_inner) as inner:
                tif,=[q for q in inner.infolist() if q.filename.endswith('.tif')]
                # A COG keeps its IFDs at the start. The inner ZIP still has
                # deflate compression, so only this prefix is decompressed.
                with inner.open(tif) as stream:prefix=stream.read(8*1024*1024)
                with tifffile.TiffFile(io.BytesIO(prefix)) as tf:
                    p=tf.pages[0]
                    sx,sy,_=p.tags[33550].value
                    _,_,_,ox,oy,_=p.tags[33922].value
                    rows.append(dict(sensor=sensor,outer_member=member.filename,
                        inner_member=tif.filename,width=p.imagewidth,height=p.imagelength,
                        tile_width=p.tilewidth,tile_height=p.tilelength,dtype=str(p.dtype),
                        compression=p.compression.name,origin_lon=ox,origin_lat=oy,
                        scale_lon=sx,scale_lat=sy,inner_compression=tif.compress_type,
                        full_tiff_bytes=tif.file_size))
    sites_path=ROOT/'data'/'cobalt-sites.geojson'
    if not sites_path.exists():
        url='https://raw.githubusercontent.com/byrohan/wonder/511adac4a06ccaf7b29be295f183a60390dfedce/find-mh370-and-novelty-related-to-it/results/sites.geojson'
        with urllib.request.urlopen(url,timeout=60) as response:raw=response.read(5_000_001)
        if len(raw)>5_000_000:raise ValueError('Unexpected outline size')
        sites_path.parent.mkdir(exist_ok=True);sites_path.write_bytes(raw)
    sites=json.loads(sites_path.read_text(encoding='utf-8-sig'))
    checks=[]
    from shapely.geometry import shape
    for f in sites['features']:
        rank=f['properties']['rank']
        if rank not in (6,7):continue
        sensor='gophoenix' if rank==6 else 'deeptow'
        meta=next(x for x in rows if x['sensor']==sensor)
        west,south,east,north=shape(f['geometry']).bounds
        cols=[(v-meta['origin_lon'])/meta['scale_lon'] for v in (west,east)]
        rs=[(meta['origin_lat']-v)/meta['scale_lat'] for v in (north,south)]
        edges=[abs(v-round(v/meta['tile_width'])*meta['tile_width']) for v in cols]
        edges += [abs(v-round(v/meta['tile_height'])*meta['tile_height']) for v in rs]
        checks.append(dict(rank=rank,sensor=sensor,outline_bounds=[west,south,east,north],
            bbox_edges_distance_to_nearest_current_tiff_tile_edge_pixels=edges,
            all_bbox_edges_within3pixels_of_tile_grid=all(x<=3 for x in edges),
            caveat='Uses the R4 combined common-grid outline simplified by 5 m. It is not aligned to the nearest-sensor current TIFF tile grid. Overlapping sensors can trim a combined blank, so this does not exclude missing tiles, missing source lines, or upstream processing/export effects.'))
    result=dict(source_url=URL,etag=ETAG,source_size=SIZE,
        bytes_transferred=remote.bytes_fetched,range_requests=remote.requests,
        metadata=rows,outline_tile_checks=checks)
    out=ROOT/'results'/'archive_metadata.json'
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':run()
