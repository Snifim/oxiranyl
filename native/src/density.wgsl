// Orthographic volume integration in the same world frame as scene.wgsl.
struct Camera {
    rotation: mat4x4<f32>,
    center: vec4<f32>,
    screen: vec4<f32>,
    style: vec4<f32>,
}
@group(0) @binding(0) var<uniform> cam: Camera;
@group(0) @binding(1) var<uniform> bounds: vec4<f32>;
@group(0) @binding(2) var field: texture_3d<f32>;
@group(0) @binding(3) var linear_filter: sampler;

struct Ray {
    @builtin(position) pos: vec4<f32>,
    @location(0) origin: vec3<f32>,
    @location(1) direction: vec3<f32>,
}

@vertex fn vs(@builtin(vertex_index) id: u32) -> Ray {
    let ndc = vec2<f32>(f32((id << 1u) & 2u), f32(id & 2u)) * 2.0 - 1.0;
    let plane = (ndc - cam.screen.zw) / cam.screen.xy;
    let inv = transpose(cam.rotation);
    var ray: Ray;
    // Screen-space overlay behind opaque sticks. Receptor layers are composited last.
    ray.pos = vec4<f32>(ndc, 0.999, 1.0);
    ray.origin = (cam.center.xyz - bounds.xyz + (inv * vec4<f32>(plane, 0., 0.)).xyz) / bounds.w + vec3<f32>(0.5);
    ray.direction = (inv * vec4<f32>(0.,0.,1.,0.)).xyz;
    return ray;
}

fn thermal(t: f32) -> vec3<f32> {
    let cyan = vec3<f32>(95.,240.,232.);
    let blue = vec3<f32>(110.,176.,255.);
    let violet = vec3<f32>(194.,149.,255.);
    let coral = vec3<f32>(255.,132.,137.);
    let gold = vec3<f32>(255.,209.,101.);
    let x = clamp(t,0.,1.) * 4.;
    if x < 1. { return mix(cyan,blue,x)/255.; }
    if x < 2. { return mix(blue,violet,x-1.)/255.; }
    if x < 3. { return mix(violet,coral,x-2.)/255.; }
    return mix(coral,gold,x-3.)/255.;
}

@fragment fn fs(ray: Ray) -> @location(0) vec4<f32> {
    let dir = select(ray.direction, vec3<f32>(1e-7), abs(ray.direction) < vec3<f32>(1e-7));
    let a = -ray.origin/dir;
    let b = (vec3<f32>(1.)-ray.origin)/dir;
    let lo = min(a,b);
    let hi = max(a,b);
    let start = max(max(lo.x,lo.y),lo.z);
    let end = min(min(hi.x,hi.y),hi.z);
    if start >= end { discard; }
    let n = f32(textureDimensions(field).x);
    let dt = 0.65/(n-1.);
    let decode = vec2<f32>(256.,1.)/257.;
    var rgba = vec4<f32>(0.);
    for (var t = start; t <= end; t += dt) {
        let uv = (ray.origin + t*ray.direction)*((n-1.)/n) + vec3<f32>(0.5/n);
        let v = textureSampleLevel(field,linear_filter,uv,0.);
        let density = dot(v.rg,decode);
        if density > 0.005 {
            let color = thermal(dot(v.ba,decode)/density);
            let alpha = 1. - exp(-cam.style.z*dt*bounds.w*density);
            rgba = rgba*(1.-alpha) + vec4<f32>(color,1.)*alpha;
        }
    }
    return rgba;
}
