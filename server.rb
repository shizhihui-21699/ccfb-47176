# -*- coding: utf-8 -*-
# 二元合金相图计算服务 —— 正规溶液模型(Regular Solution Model)
#
# 模型:
#   G^φ(x,T) = (1-x)·G_A^φ + x·G_B^φ + RT[x·lnx + (1-x)·ln(1-x)] + Ω^φ·x(1-x)
#   纯组元格点能(以固相为参考):
#     G_i^L(T) - G_i^S(T) = ΔS_f,i · (T_m,i - T),   G_i^S ≡ 0
#
# 两相平衡由 G-x 曲线的下凸包(lower convex hull)求得:
#   凸包上相邻顶点若来自同一条曲线的相邻网格点 → 单相区;
#   否则为公切线(连接线), 两端点即该温度下的平衡成分。
#   固相出现混溶间隙时, 固相曲线自身的公切线自动给出 α/β 两相区;
#   共晶点为两条液相线汇合处(液相-固相连接线消失、α-β 连接线出现的温度)。
#
# 运行: ruby server.rb  然后打开 http://localhost:4567

require 'socket'
require 'json'

R_GAS = 8.314 # J/(mol·K)
PORT  = (ENV['PORT'] || 4567).to_i

DEFAULTS = {
  'tmA' => 1100.0, 'tmB' => 1500.0,   # 熔点 (K)
  'dsA' => 10.0,   'dsB' => 10.0,     # 熔化熵 (J/mol·K)
  'wL'  => 0.0,    'wS'  => 0.0       # 相互作用参数 Ω (J/mol)
}

# ---------- 热力学计算 ----------

# 液相/固相吉布斯自由能曲线, x 网格 0..1 共 n+1 点
def g_curves(p, t, n)
  rt  = R_GAS * t
  gla = p['dsA'] * (p['tmA'] - t)   # 纯 A 液相相对固相的格点能
  glb = p['dsB'] * (p['tmB'] - t)
  wl  = p['wL']; ws = p['wS']
  gl = Array.new(n + 1); gs = Array.new(n + 1)
  (0..n).each do |i|
    x = i.to_f / n
    mix = 0.0
    mix += x * Math.log(x)           if x > 1e-15
    mix += (1.0 - x) * Math.log(1.0 - x) if x < 1.0 - 1e-15
    ideal = rt * mix
    gl[i] = (1.0 - x) * gla + x * glb + ideal + wl * x * (1.0 - x)
    gs[i] =                    ideal + ws * x * (1.0 - x)
  end
  [gl, gs]
end

# 下凸包 (Andrew 单调链, 点已按 x 排序)
def lower_hull(pts)
  hull = []
  pts.each do |pt|
    while hull.size >= 2
      o = hull[-2]; a = hull[-1]
      cross = (a[0] - o[0]) * (pt[1] - o[1]) - (a[1] - o[1]) * (pt[0] - o[0])
      break if cross > 0
      hull.pop
    end
    hull << pt
  end
  hull
end

# 某一温度下的平衡相区划分
# 返回段数组: [1, 相, nil, x1, x2] 单相区 / [2, 相1, 相2, x1, x2] 两相区(公切线)
def row_segments(p, t, n)
  gl, gs = g_curves(p, t, n)
  pts = []
  (0..n).each do |i|
    x = i.to_f / n
    pts << [x, gl[i], 'L', i]
    pts << [x, gs[i], 'S', i]
  end
  pts.sort_by! { |pt| [pt[0], pt[2]] }
  hull = lower_hull(pts)
  segs = []
  hull.each_cons(2) do |a, b|
    next if b[0] - a[0] < 1e-9
    if a[2] == b[2] && b[3] - a[3] == 1
      segs << [1, a[2], nil, a[0], b[0]]       # 同曲线相邻点 → 单相
    else
      segs << [2, a[2], b[2], a[0], b[0]]       # 公切线 → 两相
    end
  end
  # 合并相邻同相单相区, 减小数据量
  merged = []
  segs.each do |s|
    if s[0] == 1 && !merged.empty? && merged[-1][0] == 1 &&
       merged[-1][1] == s[1] && (merged[-1][4] - s[3]).abs < 1e-9
      merged[-1][4] = s[4]
    else
      merged << s.dup
    end
  end
  merged.each { |s| s[3] = s[3].round(4); s[4] = s[4].round(4) }
end

# 共晶点: 沿温度从高到低扫描, 找到"液相-固相连接线消失、α-β 连接线出现"的温度
def detect_eutectic(rows)
  (0...rows.size - 1).each do |i|
    cur = rows[i]['segs']; nxt = rows[i + 1]['segs']
    ls = cur.select { |s| s[0] == 2 && [s[1], s[2]].include?('L') && [s[1], s[2]].include?('S') }
    next if ls.empty?
    nxt_has_l = nxt.any? { |s| s[1] == 'L' || s[2] == 'L' }
    ss = nxt.select { |s| s[0] == 2 && s[1] == 'S' && s[2] == 'S' }
    next if nxt_has_l || ss.empty?
    xl = ls.map { |s| s[1] == 'L' ? s[3] : s[4] }
    return {
      't'  => rows[i]['t'],
      'xE' => (xl.sum / xl.size).round(4),   # 两条液相线交点成分
      'xA' => ss[0][3].round(4),             # 共晶温度下 α 成分
      'xB' => ss[0][4].round(4)              # 共晶温度下 β 成分
    }
  end
  nil
end

def compute_diagram(p)
  n     = 800   # 成分网格
  rows  = 200   # 温度行数
  tmax  = [p['tmA'], p['tmB']].max + 50.0
  tmin  = [p['tmA'], p['tmB']].min * 0.55
  tmin  = 100.0 if tmin < 100.0
  data = []
  rows.times do |k|
    t = tmax - (tmax - tmin) * k / (rows - 1.0)   # 从高温到低温
    data << { 't' => t.round(1), 'segs' => row_segments(p, t, n) }
  end
  has_gap = data.any? { |r| r['segs'].any? { |s| s[0] == 2 && s[1] == 'S' && s[2] == 'S' } }
  {
    'tmin' => tmin.round(1), 'tmax' => tmax.round(1),
    'rows' => data,
    'eutectic' => detect_eutectic(data),
    'hasGap' => has_gap
  }
end

# 某一温度下的 G-x 曲线(供前端画自由能曲线与公切线)
def compute_curves(p, t)
  n = 400
  gl, gs = g_curves(p, t, n)
  {
    't'    => t.round(1),
    'x'    => (0..n).map { |i| (i.to_f / n).round(4) },
    'gl'   => gl.map { |v| v.round(1) },
    'gs'   => gs.map { |v| v.round(1) },
    'segs' => row_segments(p, t, 800)
  }
end

# ---------- HTTP 服务(纯标准库, 无外部依赖) ----------

def model_params(q)
  p = {}
  DEFAULTS.each { |k, v| p[k] = (q[k] && q[k] != '') ? q[k].to_f : v }
  p
end

def respond(sock, status, type, body)
  sock.write "HTTP/1.1 #{status}\r\n"
  sock.write "Content-Type: #{type}; charset=utf-8\r\n"
  sock.write "Content-Length: #{body.bytesize}\r\n"
  sock.write "Connection: close\r\n\r\n"
  sock.write body
end

def handle(sock)
  line = sock.gets
  return unless line
  _method, path, _ver = line.split
  return unless path
  while (h = sock.gets) && h.strip != ''; end   # 丢弃请求头
  uri, query = path.split('?', 2)
  q = {}
  query.to_s.split('&').each { |kv| k, v = kv.split('=', 2); q[k] = v.to_s }

  case uri
  when '/', '/index.html'
    body = File.read(File.join(__dir__, 'public', 'index.html'))
    respond(sock, '200 OK', 'text/html', body)
  when '/api/diagram'
    respond(sock, '200 OK', 'application/json', JSON.generate(compute_diagram(model_params(q))))
  when '/api/curves'
    t = q['t'].to_f
    t = 300.0 if t <= 0
    respond(sock, '200 OK', 'application/json', JSON.generate(compute_curves(model_params(q), t)))
  else
    respond(sock, '404 Not Found', 'text/plain', 'not found')
  end
end

server = TCPServer.new('0.0.0.0', PORT)
puts "二元合金相图计算系统(正规溶液模型)"
puts "请在浏览器打开: http://localhost:#{PORT}"
loop do
  Thread.start(server.accept) do |sock|
    begin
      handle(sock)
    rescue StandardError => e
      warn "request error: #{e.message}"
    ensure
      sock.close rescue nil
    end
  end
end
