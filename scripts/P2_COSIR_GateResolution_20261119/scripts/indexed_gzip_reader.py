"""Read-only seekable gzip using in-memory zlib checkpoints; no expanded disk copy.

Checkpoints contain decoder states, not biological arrays. Each open builds and
CRC-validates the complete gzip stream. Concatenated members are rejected until
explicitly supported. Caller must independently verify the compressed SHA256.
"""
import io,zlib,bisect,collections
class IndexedGzipReader(io.RawIOBase):
    def __init__(self,path,spacing=16*1024*1024,chunk=65536,progress=None):
        super().__init__();self._source=open(path,'rb');self._chunk=chunk
        self._points=[];dec=zlib.decompressobj(31);pending=b'';pos=0;next_point=spacing
        self._points.append((0,0,b'',dec.copy()))
        while not dec.eof:
            if not pending:
                pending=self._source.read(chunk)
                if not pending:raise ValueError('STOP_TRUNCATED_GZIP')
            out=dec.decompress(pending,next_point-pos);pending=dec.unconsumed_tail;pos+=len(out)
            if pos==next_point and not dec.eof:
                self._points.append((pos,self._source.tell(),pending,dec.copy()));next_point+=spacing
                if progress and len(self._points)%64==0:progress(pos,self._source.tell())
        if dec.unused_data or self._source.read(1):raise ValueError('STOP_UNSUPPORTED_GZIP_TRAILING_MEMBERS')
        self.size=pos;self._starts=[p[0] for p in self._points];self._position=0;self._spacing=spacing
        self._hot=collections.OrderedDict()
        self._restore(0)
    def _restore(self,index):
        self._decoded_pos,offset,self._pending,state=self._points[index]
        self._decoder=state.copy();self._source.seek(offset)
    def _snapshot(self):return (self._decoded_pos,self._source.tell(),self._pending,self._decoder.copy())
    def _restore_snapshot(self,snapshot):
        self._decoded_pos,offset,self._pending,state=snapshot;self._decoder=state.copy();self._source.seek(offset)
    def _consume(self,n,keep):
        pieces=[];done=0
        while done<n:
            if not self._pending:
                self._pending=self._source.read(self._chunk)
                if not self._pending:break
            # A long seek must not request a multi-gigabyte zlib output buffer.
            b=self._decoder.decompress(self._pending,min(n-done,1024*1024));self._pending=self._decoder.unconsumed_tail
            done+=len(b);self._decoded_pos+=len(b)
            if keep:pieces.append(b)
            if self._decoder.eof:break
        if done!=n:raise ValueError('STOP_SHORT_DECOMPRESSED_READ')
        return b''.join(pieces) if keep else None
    def readable(self):return True
    def seekable(self):return True
    def writable(self):return False
    def tell(self):return self._position
    def seek(self,offset,whence=0):
        p=offset if whence==0 else self._position+offset if whence==1 else self.size+offset if whence==2 else -1
        if p<0:raise ValueError('negative or invalid seek')
        self._position=p;return p
    def read(self,n=-1):
        if n is None or n<0:n=max(0,self.size-self._position)
        n=min(n,max(0,self.size-self._position))
        if n==0:return b''
        index=bisect.bisect_right(self._starts,self._position)-1
        pointpos=self._starts[index];key=self._position//self._spacing
        hot=self._hot.get(key)
        current_ok=pointpos<=self._decoded_pos<=self._position
        if hot and pointpos<=hot[0]<=self._position and (not current_ok or hot[0]>self._decoded_pos):
            self._restore_snapshot(hot)
        elif not current_ok:self._restore(index)
        if self._decoded_pos<self._position:self._consume(self._position-self._decoded_pos,False)
        b=self._consume(n,True);self._position+=n
        key=self._decoded_pos//self._spacing;self._hot[key]=self._snapshot();self._hot.move_to_end(key)
        while len(self._hot)>16:self._hot.popitem(last=False)
        return b
    def readinto(self,b):
        data=self.read(len(b));b[:len(data)]=data;return len(data)
    def close(self):
        if not self.closed:self._source.close()
        super().close()
