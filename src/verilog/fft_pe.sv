// 8-point Real FFT datapath

module fft8_datapath (
    input  wire clk,
    input  wire rst,
    input  wire in_valid,
    input  wire signed [11:0] x0, x1, x2, x3, x4, x5, x6, x7,
    output reg out_valid,
    output reg signed [15:0] X0_re,
    output reg signed [15:0] X1_re, X1_im,
    output reg signed [15:0] X2_re, X2_im,
    output reg signed [15:0] X3_re, X3_im,
    output reg signed [15:0] X4_re
);

    function automatic signed [15:0] sat_add16
        (input signed [15:0] a, input signed [15:0] b);
        logic signed [16:0] s;
        begin
            s = a + b;
            if (s > 17'sd32767) sat_add16 = 16'sd32767;
            else if (s < -17'sd32768) sat_add16 = -16'sd32768;
            else sat_add16 = s[15:0];
        end
    endfunction

    function automatic signed [15:0] sat_sub16
        (input signed [15:0] a, input signed [15:0] b);
        logic signed [16:0] s;
        begin
            s = a - b;
            if (s > 17'sd32767) sat_sub16 = 16'sd32767;
            else if (s < -17'sd32768) sat_sub16 = -16'sd32768;
            else sat_sub16 = s[15:0];
        end
    endfunction

    // Real number x twiddle multiply and >>> 15 for floor 
    function automatic signed [15:0] mul_trunc
        (input signed [15:0] a, input signed [15:0] w);
        logic signed [31:0] p;
        logic signed [16:0] sh;
        begin
            p  = a * w;
            sh = p >>> 15;
            if (sh > 17'sd32767) mul_trunc = 16'sd32767;
            else if (sh < -17'sd32768) mul_trunc = -16'sd32768;
            else mul_trunc = sh[15:0];
        end
    endfunction

    localparam signed [15:0] W1_R = 16'sd23170, W1_I = - 16'sd23170; // W8^1
    localparam signed [15:0] W3_R = - 16'sd23170, W3_I = - 16'sd23170; // W8^3

    // input has to upscaled from Q1.11 -> Q2.14 (therefore <<3)
    wire signed [15:0] xa [0:7];
    assign xa[0] = {{4{x0[11]}}, x0} <<< 3;
    assign xa[1] = {{4{x1[11]}}, x1} <<< 3;
    assign xa[2] = {{4{x2[11]}}, x2} <<< 3;
    assign xa[3] = {{4{x3[11]}}, x3} <<< 3;
    assign xa[4] = {{4{x4[11]}}, x4} <<< 3;
    assign xa[5] = {{4{x5[11]}}, x5} <<< 3;
    assign xa[6] = {{4{x6[11]}}, x6} <<< 3;
    assign xa[7] = {{4{x7[11]}}, x7} <<< 3;

    // stage 1 (Q2.14): real sums/diffs + quantized twiddle factors 
    wire signed [15:0] u_c [0:3];
    wire signed [15:0] d_c [0:3];
    genvar gk;
    generate
        for (gk = 0; gk < 4; gk = gk + 1) begin
            assign u_c[gk] = sat_add16(xa[gk], xa[gk+4]);
            assign d_c[gk] = sat_sub16(xa[gk], xa[gk+4]);
        end
    endgenerate

    wire signed [15:0] v0r_c = d_c[0]; // W^0 = 1 therefore bypass
    wire signed [15:0] v1r_c = mul_trunc(d_c[1], W1_R);
    wire signed [15:0] v1i_c = mul_trunc(d_c[1], W1_I);
    wire signed [15:0] v2i_c = sat_sub16(16'sd0, d_c[2]); // W^2 = -j
    wire signed [15:0] v3r_c = mul_trunc(d_c[3], W3_R);
    wire signed [15:0] v3i_c = mul_trunc(d_c[3], W3_I);

    // stage-1 registers, stored as Q3.13 (>>>1)
    reg signed [15:0] u_q [0:3];
    reg signed [15:0] v0r_q, v1r_q, v1i_q, v2i_q, v3r_q, v3i_q;
    reg vld_1;

    always @(posedge clk) 
    begin
        if (rst) 
        begin
            vld_1 <= 1'b0;
        end 
        else 
        begin
            u_q[0] <= u_c[0] >>> 1;
            u_q[1] <= u_c[1] >>> 1;
            u_q[2] <= u_c[2] >>> 1;
            u_q[3] <= u_c[3] >>> 1;
            v0r_q <= v0r_c >>> 1;
            v1r_q <= v1r_c >>> 1;
            v1i_q <= v1i_c >>> 1;
            v2i_q <= v2i_c >>> 1;
            v3r_q <= v3r_c >>> 1;
            v3i_q <= v3i_c >>> 1;
            vld_1 <= in_valid;
        end
    end

    // stage 2 (Q3.13): even branch + qauntized odd branch
    wire signed [15:0] p0_c = sat_add16(u_q[0], u_q[2]);
    wire signed [15:0] p1_c = sat_add16(u_q[1], u_q[3]);
    wire signed [15:0] q0_c = sat_sub16(u_q[0], u_q[2]);
    wire signed [15:0] q1i_c = sat_sub16(u_q[3], u_q[1]); // -j*(u1-u3)
    wire signed [15:0] r0r_c = v0r_q;
    wire signed [15:0] r0i_c = v2i_q;
    wire signed [15:0] r1r_c = sat_add16(v1r_q, v3r_q);
    wire signed [15:0] r1i_c = sat_add16(v1i_q, v3i_q);

    // stage-2 registers, stored as Q4.12 therefore >>> 1 
    reg signed [15:0] p0_q, p1_q, q0_q, q1i_q;
    reg signed [15:0] r0r_q, r0i_q, r1r_q, r1i_q;
    reg vld_2;

    always @(posedge clk) begin
        if (rst) begin
            vld_2 <= 1'b0;
        end else begin
            p0_q <= p0_c >>> 1;
            p1_q <= p1_c >>> 1;
            q0_q <= q0_c >>> 1;
            q1i_q <= q1i_c >>> 1;
            r0r_q <= r0r_c >>> 1;
            r0i_q <= r0i_c >>> 1;
            r1r_q <= r1r_c >>> 1;
            r1i_q <= r1i_c >>> 1;
            vld_2 <= vld_1;
        end
    end

    // stage 3 (Q4.12): No products are required
    // X3 = conj(r0 - r1)
    always @(posedge clk) begin
        if (rst) begin
            out_valid <= 1'b0;
        end else begin
            X0_re <= sat_add16(p0_q, p1_q);
            X4_re <= sat_sub16(p0_q, p1_q);
            X2_re <= q0_q;
            X2_im <= q1i_q;
            X1_re <= sat_add16(r0r_q, r1r_q);
            X1_im <= sat_add16(r0i_q, r1i_q);
            X3_re <= sat_sub16(r0r_q, r1r_q);
            X3_im <= sat_sub16(r1i_q, r0i_q);
            out_valid <= vld_2;
        end
    end

endmodule