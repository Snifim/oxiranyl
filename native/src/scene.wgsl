struct Camera {
    rotation: mat4x4<f32>,
    center: vec4<f32>,
    screen: vec4<f32>,
    style: vec4<f32>,
}
@group(0) @binding(0) var<uniform> cam: Camera;
struct Out {
    @builtin(position) pos: vec4<f32>,
    @location(0) normal: vec3<f32>,
    @location(1) color: vec3<f32>,
    @location(2) depth: f32,
    @location(3) layer: f32,
}
@vertex fn vs(@location(0) p:vec3<f32>, @location(1) normal:vec3<f32>,
              @location(2) color:vec3<f32>, @location(3) layer:f32) -> Out {
    let v=(cam.rotation*vec4(p-cam.center.xyz,0.)).xyz;
    var out:Out;
    // Separate depth ranges keep the ligand legible in a cutaway.
    let depth=select(select(0.74,0.56,layer>0.2),0.24,layer>0.5)-clamp(v.z*cam.center.w,-0.23,0.23);
    out.pos=vec4(v.xy*cam.screen.xy+cam.screen.zw,depth,1.);
    out.color=color;
    out.normal=(cam.rotation*vec4(normal,0.)).xyz;
    out.depth=v.z;out.layer=layer;
    return out;
}
@fragment fn fs(i:Out, @builtin(front_facing) front:bool) -> @location(0) vec4<f32>{
    let protein=i.layer<0.2;
    if protein && i.depth>cam.style.x { discard; }
    let n0=normalize(i.normal);
    let n=select(-n0,n0,n0.z>0.);
    let l=normalize(vec3(-0.48,0.7,0.64));
    let diffuse=max(0.,dot(n,l));
    let spec=pow(max(0.,dot(n,normalize(l+vec3(0.,0.,1.)))),32.);
    let rim=pow(1.-max(0.,n.z),3.);
    var rgb=i.color*(0.48+0.50*diffuse+0.1*n.z)+vec3(0.32*spec+0.04*rim);
    if protein {
        rgb=mix(rgb,vec3(0.985,0.987,0.995),clamp(1.-cam.style.y+0.009*max(0.,-i.depth),0.,0.88));
    }
    return vec4(rgb,select(1.,cam.style.w,protein));
}
