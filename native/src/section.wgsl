// Orthographic section through the same smoothed grid as the protein shell.
struct Camera {
    rotation: mat4x4<f32>,
    center: vec4<f32>,
    screen: vec4<f32>,
    style: vec4<f32>,
    layers: vec4<f32>,
}
@group(0) @binding(0) var<uniform> cam: Camera;
@group(0) @binding(1) var<uniform> bounds: vec4<f32>;
@group(0) @binding(2) var field: texture_3d<f32>;
@group(0) @binding(3) var linear_filter: sampler;

struct Plane {
    @builtin(position) pos: vec4<f32>,
    @location(0) grid: vec3<f32>,
}
@vertex fn vs(@builtin(vertex_index) id: u32) -> Plane {
    let ndc = vec2<f32>(f32((id << 1u) & 2u), f32(id & 2u)) * 2. - 1.;
    let xy = (ndc - cam.screen.zw) / cam.screen.xy;
    let front = cam.style.x;
    let world = cam.center.xyz + (transpose(cam.rotation) * vec4(xy, front, 0.)).xyz;
    var plane: Plane;
    plane.grid = (world - bounds.xyz) / bounds.w + vec3(0.5);
    plane.pos = vec4(ndc, 0.5 - clamp(front * cam.center.w, -0.49, 0.49), 1.);
    return plane;
}
@fragment fn fs(plane: Plane) -> @location(0) vec4<f32> {
    let n = f32(textureDimensions(field).x);
    let uv = (plane.grid * (n - 1.) + 0.5) / n;
    let value = textureSampleLevel(field, linear_filter, uv, 0.).r;
    let pixel = max(fwidth(value), 0.0001);
    if any(plane.grid < vec3(0.)) || any(plane.grid > vec3(1.)) || value < 0.5 { discard; }
    // Matte graphite distinguishes exposed interior from the lit outer shell.
    // Keep the contour approximately two pixels wide across zoom levels.
    let rim = 1. - smoothstep(0.4, 2.2, (value - 0.5) / pixel);
    let face = mix(vec3(0.51, 0.56, 0.61), vec3(0.36, 0.41, 0.46), cam.style.y);
    return vec4(mix(face, vec3(0.80, 0.84, 0.87), rim), cam.style.w);
}
