struct Camera {
    rotation: mat4x4<f32>,
    center: vec4<f32>,
    screen: vec4<f32>,
    style: vec4<f32>, // front depth, contrast, volume opacity, surface opacity
    layers: vec4<f32>, // back depth, ribbon opacity, light azimuth, ambient occlusion
    wires: vec4<f32>, // opacity, surface tone, ribbon tone, carbon tone
    contrast: vec4<f32>, // light canvas
    surface_color: vec4<f32>,
    backbone_color: vec4<f32>,
    wire_color: vec4<f32>,
    ligand_color: vec4<f32>,
}
@group(0) @binding(0) var<uniform> cam: Camera;
struct Out {
    @builtin(position) pos: vec4<f32>,
    @location(0) normal: vec3<f32>,
    @location(1) color: vec3<f32>,
    @location(2) depth: f32,
    @location(3) layer: f32,
    @location(4) occlusion: f32,
}
@vertex fn vs(@location(0) p:vec3<f32>, @location(1) normal:vec3<f32>,
              @location(2) color:vec3<f32>, @location(3) layer:f32, @location(4) occlusion:f32) -> Out {
    let v=(cam.rotation*vec4(p-cam.center.xyz,0.)).xyz;
    var out:Out;
    // Shared camera depth for every element. Never float a ligand above the receptor.
    let depth=0.5-clamp(v.z*cam.center.w,-0.49,0.49);
    out.pos=vec4(v.xy*cam.screen.xy+cam.screen.zw,depth,1.);
    out.color=color;
    out.normal=(cam.rotation*vec4(normal,0.)).xyz;
    out.depth=v.z;out.layer=layer;out.occlusion=occlusion;
    return out;
}
fn tone(code:f32) -> vec3<f32> {
    if code > 6.5 { return vec3(0.43, 1.09, 1.00); }
    if code > 5.5 { return vec3(1.48, 0.69, 0.54); }
    if code > 4.5 { return vec3(1.07, 0.62, 1.06); }
    if code > 3.5 { return vec3(0.70, 0.90, 1.25); }
    if code > 2.5 { return vec3(1.13, 0.94, 0.65); }
    if code > 1.5 { return vec3(0.65, 1.02, 0.84); }
    if code > 0.5 { return vec3(0.54, 0.57, 0.60); }
    return vec3(1.);
}
@fragment fn fs(i:Out, @builtin(front_facing) front:bool) -> @location(0) vec4<f32>{
    let protein=i.layer<0.2;
    let wire=i.layer>1.5;
    let alpha=select(select(cam.style.w,cam.layers.y,i.layer>0.05),cam.wires.x,wire);
    if (protein || wire) && (i.depth>cam.style.x || i.depth<cam.layers.x || alpha<=0.) { discard; }
    let n0=normalize(i.normal);
    let n=select(-n0,n0,n0.z>0.);
    let l=normalize(vec3(0.84*sin(cam.layers.z),0.84*cos(cam.layers.z),0.64));
    let diffuse=max(0.,dot(n,l));
    let spec=pow(max(0.,dot(n,normalize(l+vec3(0.,0.,1.)))),32.);
    let rim=pow(1.-max(0.,n.z),3.);
    // .w is an explicit override bit. Black and fully transparent layers are independent.
    var custom=vec4<f32>(0.);
    if protein {
        custom=select(cam.surface_color,cam.backbone_color,i.layer > 0.05);
    } else if i.layer > 0.5 && i.occlusion > 0.5 {
        custom=select(cam.ligand_color,cam.wire_color,wire);
    }
    let base=select(i.color,custom.xyz,custom.w>0.5);
    var rgb=base*(0.48+0.50*diffuse+0.1*n.z)+vec3(select(0.26,0.095,protein)*spec+0.035*rim);
    if protein {
        rgb=mix(rgb,vec3(0.985,0.987,0.995),clamp(1.-cam.style.y+0.009*max(0.,-i.depth),0.,0.88));
        rgb *= 1. - cam.layers.w * i.occlusion * 0.76;
        // Tone down specular highlights near the cut and give the visible slab depth.
        if cam.style.x < 1e5 && i.layer < 0.05 {
            let d = cam.style.x - i.depth;
            let span = min(18., cam.style.x - cam.layers.x);
            let shade = smoothstep(0., span, d);
            rgb = (rgb - vec3(0.055 * spec)) * (1. - 0.24 * shade);
            if n0.z < 0. { rgb *= 0.73; }
        }
        if custom.w < 0.5 { rgb *= tone(select(cam.wires.y, cam.wires.z, i.layer > 0.05)); }
    } else if wire && i.occlusion > 0.5 && custom.w < 0.5 {
        // Only ordinary wire carbons carry this flag. No tint on heteroatoms.
        rgb *= tone(cam.wires.w);
    }
    // An achromatic silhouette keeps pale atoms visible on a soft-white canvas.
    // Scientific hue, depth ordering, cut planes and opacity stay unchanged.
    if !protein && cam.contrast.x > 0.5 {
        let pale = smoothstep(0.48, 0.84, min(base.r, min(base.g, base.b)));
        rgb *= 1. - 0.32 * pale * (1. - smoothstep(0.12, 0.58, n.z));
    }
    return vec4(rgb,select(1.,alpha,protein || wire));
}
