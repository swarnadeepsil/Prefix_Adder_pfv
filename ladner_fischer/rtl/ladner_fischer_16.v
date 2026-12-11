// pfx_adder: n=16, prefix operators=32, depth=4
module pfx_adder (input [15:0] a, input [15:0] b, output [16:0] s);
  wire [15:0] g = a & b;   // stage 1: half adders
  wire [15:0] p = a ^ b;
  // level 0: [1:1] • [0:0]
  wire G_0_1 = g[1] | (p[1] & g[0]);
  // level 0: [3:3] • [2:2]
  wire G_0_3 = g[3] | (p[3] & g[2]);
  wire P_0_3 = p[3] & p[2];
  // level 0: [5:5] • [4:4]
  wire G_0_5 = g[5] | (p[5] & g[4]);
  wire P_0_5 = p[5] & p[4];
  // level 0: [7:7] • [6:6]
  wire G_0_7 = g[7] | (p[7] & g[6]);
  wire P_0_7 = p[7] & p[6];
  // level 0: [9:9] • [8:8]
  wire G_0_9 = g[9] | (p[9] & g[8]);
  wire P_0_9 = p[9] & p[8];
  // level 0: [11:11] • [10:10]
  wire G_0_11 = g[11] | (p[11] & g[10]);
  wire P_0_11 = p[11] & p[10];
  // level 0: [13:13] • [12:12]
  wire G_0_13 = g[13] | (p[13] & g[12]);
  wire P_0_13 = p[13] & p[12];
  // level 0: [15:15] • [14:14]
  wire G_0_15 = g[15] | (p[15] & g[14]);
  wire P_0_15 = p[15] & p[14];
  // level 1: [2:2] • [1:0]
  wire G_1_2 = g[2] | (p[2] & G_0_1);
  // level 1: [3:2] • [1:0]
  wire G_1_3 = G_0_3 | (P_0_3 & G_0_1);
  // level 1: [6:6] • [5:4]
  wire G_1_6 = g[6] | (p[6] & G_0_5);
  wire P_1_6 = p[6] & P_0_5;
  // level 1: [7:6] • [5:4]
  wire G_1_7 = G_0_7 | (P_0_7 & G_0_5);
  wire P_1_7 = P_0_7 & P_0_5;
  // level 1: [10:10] • [9:8]
  wire G_1_10 = g[10] | (p[10] & G_0_9);
  wire P_1_10 = p[10] & P_0_9;
  // level 1: [11:10] • [9:8]
  wire G_1_11 = G_0_11 | (P_0_11 & G_0_9);
  wire P_1_11 = P_0_11 & P_0_9;
  // level 1: [14:14] • [13:12]
  wire G_1_14 = g[14] | (p[14] & G_0_13);
  wire P_1_14 = p[14] & P_0_13;
  // level 1: [15:14] • [13:12]
  wire G_1_15 = G_0_15 | (P_0_15 & G_0_13);
  wire P_1_15 = P_0_15 & P_0_13;
  // level 2: [4:4] • [3:0]
  wire G_2_4 = g[4] | (p[4] & G_1_3);
  // level 2: [5:4] • [3:0]
  wire G_2_5 = G_0_5 | (P_0_5 & G_1_3);
  // level 2: [6:4] • [3:0]
  wire G_2_6 = G_1_6 | (P_1_6 & G_1_3);
  // level 2: [7:4] • [3:0]
  wire G_2_7 = G_1_7 | (P_1_7 & G_1_3);
  // level 2: [12:12] • [11:8]
  wire G_2_12 = g[12] | (p[12] & G_1_11);
  wire P_2_12 = p[12] & P_1_11;
  // level 2: [13:12] • [11:8]
  wire G_2_13 = G_0_13 | (P_0_13 & G_1_11);
  wire P_2_13 = P_0_13 & P_1_11;
  // level 2: [14:12] • [11:8]
  wire G_2_14 = G_1_14 | (P_1_14 & G_1_11);
  wire P_2_14 = P_1_14 & P_1_11;
  // level 2: [15:12] • [11:8]
  wire G_2_15 = G_1_15 | (P_1_15 & G_1_11);
  wire P_2_15 = P_1_15 & P_1_11;
  // level 3: [8:8] • [7:0]
  wire G_3_8 = g[8] | (p[8] & G_2_7);
  // level 3: [9:8] • [7:0]
  wire G_3_9 = G_0_9 | (P_0_9 & G_2_7);
  // level 3: [10:8] • [7:0]
  wire G_3_10 = G_1_10 | (P_1_10 & G_2_7);
  // level 3: [11:8] • [7:0]
  wire G_3_11 = G_1_11 | (P_1_11 & G_2_7);
  // level 3: [12:8] • [7:0]
  wire G_3_12 = G_2_12 | (P_2_12 & G_2_7);
  // level 3: [13:8] • [7:0]
  wire G_3_13 = G_2_13 | (P_2_13 & G_2_7);
  // level 3: [14:8] • [7:0]
  wire G_3_14 = G_2_14 | (P_2_14 & G_2_7);
  // level 3: [15:8] • [7:0]
  wire G_3_15 = G_2_15 | (P_2_15 & G_2_7);
  // stage 3: sum bits
  assign s[0] = p[0];
  assign s[1] = p[1] ^ g[0];
  assign s[2] = p[2] ^ G_0_1;
  assign s[3] = p[3] ^ G_1_2;
  assign s[4] = p[4] ^ G_1_3;
  assign s[5] = p[5] ^ G_2_4;
  assign s[6] = p[6] ^ G_2_5;
  assign s[7] = p[7] ^ G_2_6;
  assign s[8] = p[8] ^ G_2_7;
  assign s[9] = p[9] ^ G_3_8;
  assign s[10] = p[10] ^ G_3_9;
  assign s[11] = p[11] ^ G_3_10;
  assign s[12] = p[12] ^ G_3_11;
  assign s[13] = p[13] ^ G_3_12;
  assign s[14] = p[14] ^ G_3_13;
  assign s[15] = p[15] ^ G_3_14;
  assign s[16] = G_3_15;
endmodule
